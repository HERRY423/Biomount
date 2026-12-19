"""Replicate signed facts by set union. Recompute admissibility locally from host policy."""

from collections import Counter, defaultdict
from datetime import date, datetime, timezone
import json
from threading import RLock

from . import a2a_facts as wire, belnap, portable_facts, predicate_core

FORMAT = "biomount.facts/1"


def _day():
    return datetime.now(timezone.utc).date()


def _packs(names):
    if (isinstance(names, str) or not isinstance(names, (list, tuple, set, frozenset)) or not names
            or not all(isinstance(n, str) and portable_facts._PACK.fullmatch(n) for n in names)):
        raise ValueError("declare accepted rule packs")
    return frozenset(names)


class FactBus:
    """A host-owned replica. Only authenticated facts enter the log, including negative results.

    Peers exchange signed cards and parts, never serialized decisions. Only the receiving
    host sets the clock, trust roots and applicability rules.
    """

    def __init__(self, trusted, *, packs, status="supported", require_bh=False, max_age_days=30, rules=None,
                 scope=None, as_of=None, capacity=100_000, journal=None, expect_checkpoint=None, reference=None):
        self._packs = _packs(packs)
        if (type(require_bh) is not bool or status not in ("supported", "falsified")
                or type(max_age_days) is not int or not 0 <= max_age_days <= 36500
                or type(capacity) is not int or not 1 <= capacity <= 1_000_000
                or as_of is not None and type(as_of) is not date):
            raise ValueError("invalid receipt policy")
        self._clock, self._date = as_of, as_of or _day()
        self._max_age, self._bh, self._status = max_age_days, require_bh, status
        self._scope = dict(portable_facts._scope(scope)) if scope is not None else None
        self._rules = {} if rules is None else dict(rules)
        if self._rules.keys() - self._packs or not all(portable_facts._id(r) for r in self._rules.values()):
            raise ValueError("expected allowed rule hashes by pack")
        self._trusted, self._grants = {}, {}
        if not isinstance(trusted, dict) or not trusted:
            raise ValueError("independent issuer keys are required")
        for endpoint, registration in trusted.items():
            wire.endpoint(endpoint)
            allowed = self._packs
            if isinstance(registration, dict):
                if set(registration) != {"key", "packs"}:
                    raise ValueError("expected a key and a pack allowlist per issuer")
                allowed = _packs(registration["packs"]) & self._packs
                registration = registration["key"]
            key = wire.public_key(registration) if isinstance(registration, str) else registration
            wire.public_text(key)
            self._trusted[endpoint], self._grants[endpoint] = key, allowed
        self._reference = None
        if reference is not None:
            from . import session_review
            self._reference = session_review.load(reference.path, reference.pin)
            if not self._reference._public:
                raise ValueError("a reference lock must be public")
        self._capacity = capacity
        self._lock = RLock()
        self._cards, self._parts, self._index = {}, {}, defaultdict(set)
        self._by_source, self._withdrawn = defaultdict(set), set()
        self._members, self._states = {}, {}
        self._journal = None
        if journal is not None:
            from .fact_journal import Journal
            def restore(card, part):
                item = self._check(card, part)
                if not self._apply([item]):
                    raise ValueError("duplicate local journal entry")
                return item[0]
            self._journal = Journal(journal, expect_checkpoint, restore)
        elif expect_checkpoint is not None:
            raise ValueError("a checkpoint requires a local journal")

    def checkpoint(self):
        """Keep this pin independently to detect truncation on the next restart."""
        with self._lock:
            if self._journal is None:
                raise ValueError("this replica has no journal")
            return self._journal.checkpoint()

    def gate(self, *, tool="receive_evidence", entity=None):
        """Build a guard for a dedicated framework handoff tool."""
        from .fact_guard import EvidenceGate
        return EvidenceGate(self, tool=tool, entity=entity)

    def _check(self, card, part):
        card, part = wire.authenticate(card, part, self._trusted)
        payload = part["data"]["fact"]
        key = portable_facts.replay(payload)
        summary = payload["summary"]
        pack = summary["pack"]
        if pack not in self._grants[payload["issuer"]]:
            raise ValueError("issuer not authorized for this pack")
        if pack in self._rules and wire.pin(summary["rule"]) != self._rules[pack]:
            raise ValueError("rule outside host policy")
        if self._scope is not None and summary["scope"] != self._scope:
            raise ValueError("scientific scope outside host policy")
        if self._reference is not None:
            self._audit(payload, self._reference)
        return wire.pin(part), key, card, part

    def _grade(self, payload):
        assessment = payload["summary"]
        reasons = set()
        for src in payload["sources"]:
            if src["retracted"] is True or (payload["issuer"], src["sha256"]) in self._withdrawn:
                reasons.add("retracted")
            elif src["retracted"] is None:
                reasons.add("unchecked_retraction")
            if not src["observed_on"]:
                reasons.add("unknown_age")
            else:
                age = (self._date - date.fromisoformat(src["observed_on"])).days
                if age < 0:
                    reasons.add("future_evidence")
                elif age > self._max_age:
                    reasons.add("stale_evidence")
        active = not reasons
        if self._bh and not assessment["bh_valid"]:
            reasons.add("bh_required")
        if assessment["gaps"]:
            reasons.add("incomplete_evidence")
        if assessment["conflicts"]:
            reasons.add("conflicting_evidence")
        if assessment["status"] != self._status:
            reasons.add("status_mismatch")
        return active, sorted(reasons)

    def _accumulate(self, key, member):
        fact = self._members[member]
        payload = fact["payload"]
        active, reasons = self._grade(payload)
        fact.update(active=active, reasons=reasons)
        state = self._states.setdefault(key, dict(bits=0, active=0, winner=None, conflicts=False))
        if active:
            summary = payload["summary"]
            # Join both bits BEFORE applying any release filter. A valid dissenting
            # observation cannot disappear because downstream requested support.
            state["bits"] |= belnap.Truth.of(summary["status"]).value
            state["conflicts"] |= bool(summary["conflicts"])
            state["active"] += 1
            if not reasons and (state["winner"] is None or member < state["winner"]):
                state["winner"] = member

    def _refresh(self):
        now = self._clock or _day()
        if self._date != now:
            self._date = now
            self._states.clear()
            for member, fact in self._members.items():
                self._accumulate(fact["key"], member)

    def _apply(self, entries):
        """Commit a validated batch under a short replica-local lock."""
        with self._lock:
            self._refresh()
            new = {r[0]: r for r in entries if r[0] not in self._parts}
            if len(self._parts) + len(new) > self._capacity:
                raise ValueError("replica capacity exceeded")
            if self._journal is not None and new:
                self._journal.append(new.values())
            affected = set()
            for member, key, card, part in new.values():
                payload = part["data"]["fact"]
                self._cards[payload["card"]] = wire.canonical(card)
                self._parts[member] = wire.canonical(part)
                self._members[member] = dict(key=key, payload=payload)
                self._index[key].add(member)
                for src in payload["sources"]:
                    origin = (payload["issuer"], src["sha256"])
                    self._by_source[origin].add(key)
                    if src["retracted"] is True and origin not in self._withdrawn:
                        self._withdrawn.add(origin)
                        affected.update(self._by_source[origin])
                self._accumulate(key, member)
            for key in affected:
                self._states.pop(key, None)
                for member in self._index[key]:
                    self._accumulate(key, member)
            return len(new)

    def decision(self, key):
        """Lookup is constant-time between clock changes. Witness enumeration is separate."""
        with self._lock:
            self._refresh()
            state = self._states[key]
            status = belnap.Truth(state["bits"]).name
            conflict = status == "conflicted" or state["conflicts"]
            allowed = status == self._status and state["winner"] is not None and not conflict
            return dict(proposition=key, status=status, authorized=allowed, needs_review=conflict,
                        selected=state["winner"] if allowed else None, active=state["active"],
                        facts=len(self._index[key]), as_of=self._date.isoformat())

    def add(self, card, part):
        checked = self._check(card, part)
        member, key = checked[:2]
        with self._lock:
            added = self._apply([checked])
            return self._receipt(member, key, added)

    def _receipt(self, member, key, added):
        frozen = self.decision(key)
        spec = self._members[member]
        reasons = list(spec["reasons"])
        if frozen["needs_review"]:
            reasons.append("adjudication_required")
        assurance = "none"
        if spec["payload"]["summary"]["bh_valid"]:
            assurance = "issuer_attestation" if self._reference is None else "recomputed_from_declared_family"
        return dict(member=member, added=added, verified_origin=True, replayed_rule=True,
                    bh_assurance=assurance, source_bytes_verified=self._reference is not None,
                    reference_lock=self._reference.pin if self._reference is not None else None,
                    authorized=frozen["authorized"] and not reasons, reasons=reasons, group=frozen)

    def receive(self, card, message):
        """Authenticate the entire A2A message before mutating state or releasing any part."""
        msg = wire.parse(message, 1 << 20)
        if (set(msg) - {"contextId", "taskId"} != {"role", "messageId", "parts"} or msg["role"] != "ROLE_AGENT"
                or not isinstance(msg["messageId"], str) or not 1 <= len(msg["messageId"]) <= 256
                or not isinstance(msg["parts"], list) or not 1 <= len(msg["parts"]) <= 64):
            raise ValueError("expected an A2A agent message with signed parts")
        entries = [self._check(card, part) for part in msg["parts"]]
        with self._lock:
            count = self._apply(entries)
            results = [self._receipt(m, k, 0) for m, k, _, _ in entries]
            for result in results:
                del result["added"]
            return dict(authorized=all(r["authorized"] for r in results), added=count, results=results)

    @staticmethod
    def _page(items, fingerprint, limit, cursor):
        if type(limit) is not int or not 1 <= limit <= 20:
            raise ValueError("use a page size from one to twenty")
        start = 0
        if cursor is not None:
            if (not isinstance(cursor, dict) or set(cursor) != {"revision", "offset"}
                    or cursor["revision"] != fingerprint or type(cursor["offset"]) is not int
                    or not 0 < cursor["offset"] < len(items)):
                raise ValueError("review queue changed or invalid cursor, restart paging")
            start = cursor["offset"]
        end = start + limit
        return items[start:end], (dict(revision=fingerprint, offset=end) if end < len(items) else None)

    def conflicts(self, *, limit=10, cursor=None):
        """Read a stable bounded page of the current adjudication queue."""
        with self._lock:
            state = self.snapshot()
            items = state.pop("adjudicate")
            revision = wire.pin(["conflicts", state["set_sha256"], self._date.isoformat(), items])
            page, next_cursor = self._page(items, revision, limit, cursor)
            return dict(**state, adjudicate=page, adjudications=len(items), next_cursor=next_cursor)

    def witnesses(self, proposition, *, status=None, limit=5, cursor=None):
        """Find the dissenters without transferring every supporting observation."""
        with self._lock:
            if status is not None and status not in belnap.Truth.__members__:
                raise ValueError("unknown witness status")
            state = self.decision(proposition)
            members = sorted(self._index[proposition])
            revision = wire.pin(["witnesses", state, members, status])
            counts = Counter()
            selected = []
            for member in members:
                item = self._members[member]
                stance = item["payload"]["summary"]["status"]
                if item["active"]:
                    counts[stance] += 1
                if status is None or stance == status:
                    selected.append(member)
            page, next_cursor = self._page(selected, revision, limit, cursor)
            witnesses = []
            for member in page:
                item = self._members[member]
                f = item["payload"]
                witnesses.append(dict(member=member, issuer=f["issuer"], active=item["active"],
                                      reasons=list(item["reasons"]), status=f["summary"]["status"]))
            return dict(group=state, active_by_status=dict(sorted(counts.items())), total=len(selected),
                        witnesses=witnesses, next_cursor=next_cursor)

    def inspect(self, key):
        """A deterministic adjudication ticket, including inactive witnesses and gaps."""
        with self._lock:
            result = self.decision(key)
            witnesses = []
            for member in sorted(self._index[key]):
                item = self._members[member]
                f = item["payload"]
                witnesses.append(dict(member=member, issuer=f["issuer"], lock=f["lock"], active=item["active"],
                                      reasons=list(item["reasons"]), summary=json.loads(wire.canonical(f["summary"]))))
            return {**result, "witnesses": witnesses}

    def evidence(self, member):
        with self._lock:
            receipt = self._receipt(member, self._members[member]["key"], 0)
            return {**receipt, "summary": self.summary(member)}

    def summary(self, member):
        with self._lock:
            return json.loads(self._parts[member])["data"]["fact"]["summary"]

    def audit_tables(self, member, blobs):
        """Optional independent byte audit. It cannot waive age, release or conflict checks."""
        with self._lock:
            payload = json.loads(self._parts[member])["data"]["fact"]
        audit = portable_facts.audit_tables(payload, blobs)
        return {**self.evidence(member), **audit}

    def audit_review(self, member, review):
        """Only access current public tables with host-approved keys, selectors and byte pins."""
        with self._lock:
            payload = json.loads(self._parts[member])["data"]["fact"]
        audit = self._audit(payload, review)
        return {**self.evidence(member), **audit}

    @staticmethod
    def _audit(payload, review):
        from . import evidence_session as session, snapshots
        if not review._public:
            raise ValueError("expected a public reference lock")
        blobs = {}
        for src in payload["sources"]:
            pin = src["sha256"]
            if not any(e["kind"] in ("table", "anndata-var") and e.get("evidence_type") != "in_silico_prior"
                       and e["current"] == pin and portable_facts.table_spec(e) == src.get("table")
                       for e in review.events):
                raise ValueError("table or selector outside the public reference lock")
            if pin not in blobs:
                blobs[pin] = session._bytes(snapshots.safe_path(review.path.parent.resolve(), ".biomount/objects/" + pin))
        return {**portable_facts.audit_tables(payload, blobs), "reference_lock": review.pin}

    def read_range(self, member, anchors, fetch):
        from . import fact_ranges
        with self._lock:
            payload = json.loads(self._parts[member])["data"]["fact"]
        return fact_ranges.read(payload, anchors, fetch)

    def snapshot(self):
        with self._lock:
            states = [self.decision(k) for k in sorted(self._index)]
            return dict(set_sha256=wire.pin(sorted(self._parts)), facts=len(self._parts), propositions=len(states),
                        states=dict(sorted(Counter(s["status"] for s in states).items())),
                        authorized=sum(s["authorized"] for s in states),
                        adjudicate=[s["proposition"] for s in states if s["needs_review"]])

    def inventory(self):
        with self._lock:
            return frozenset(self._parts)

    def export(self, known=(), *, limit=4096):
        if type(limit) is not int or not 1 <= limit <= 4096:
            raise ValueError("exchange 1 to 4096 facts at a time")
        with self._lock:
            missing = sorted(self._parts.keys() - set(known))[:limit]
            parts = [json.loads(self._parts[m]) for m in missing]
            cards = sorted({p["data"]["fact"]["card"] for p in parts})
            return dict(format=FORMAT, cards={c: json.loads(self._cards[c]) for c in cards}, parts=parts)

    def merge(self, packet):
        """Union one delta from an untrusted peer. Verify again with this replica's trust roots."""
        if isinstance(packet, FactBus):
            count = 0
            # A peer may hold more than one bounded transfer's worth of observations.
            target = packet.inventory()
            while target - self.inventory():
                added = self.merge(packet.export(self.inventory()))
                count += added
                if not added:
                    break
            return count
        if isinstance(packet, (str, bytes)):
            if len(packet) > (80 << 20):
                raise ValueError("oversized delta")
            packet = predicate_core._decode(packet)
        if (not isinstance(packet, dict) or set(packet) != {"format", "cards", "parts"} or packet["format"] != FORMAT
                or not isinstance(packet["parts"], list) or not isinstance(packet["cards"], dict)
                or not len(packet["cards"]) <= len(packet["parts"]) <= 4096):
            raise ValueError("invalid signed fact delta")
        try:
            entries = [self._check(packet["cards"][p["data"]["fact"]["card"]], p) for p in packet["parts"]]
            if set(packet["cards"]) != {r[3]["data"]["fact"]["card"] for r in entries}:
                raise ValueError("unexpected agent card")
        except (TypeError, KeyError, IndexError) as exc:
            raise ValueError("invalid delta or missing agent card") from exc
        return self._apply(entries)
