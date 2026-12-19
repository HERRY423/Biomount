"""Exact four-state factors over physical actions, including the option to do nothing.

An ordered, reduced multi-valued decision diagram shares equal subproblems.
Branch 0 preserves today's readings. Branches 1..n are *joint* outcomes of
one action. Only those branches carry probability. Logical guarantees also
consider zero-probability outcomes and the unchanged branch.
"""

import math

from .belnap import Truth, combine

# Terminals are Belnap bits. Nonterminal indices are in topological order.
TRUTH = {op: tuple(int(combine(op, [a, b])) for a in Truth for b in Truth)
         for op in ("all", "any", "merge")}
NEGATE = (0, 2, 1, 3)
BASIS = tuple(tuple(float(i == j) for j in range(4)) for i in range(4))


class Limit(Exception):
    """A structural work limit was reached. Never infer irrelevance from this."""


def entropy(ps):
    return -math.fsum(p * math.log2(p) for p in ps if p > 0)


def _minimal(masks):
    # A bit represents a physical action, not a threshold or a graph occurrence.
    kept = []
    for mask in sorted(set(masks), key=lambda m: (bin(m).count("1"), m)):
        if not any(mask & other == other for other in kept):
            kept.append(mask)
            if len(kept) > 1024:
                raise Limit
    return kept


class Diagram:
    def __init__(self, keys, actions, *, budget=100_000):
        self.keys = keys
        self.weights = [actions[k]["probabilities"] for k in keys]
        self.nodes = [(len(keys), ())] * 4
        self.intern, self.memo = {}, {}
        self.budget = budget

    def node(self, var, children):
        if all(c == children[0] for c in children):
            return children[0]
        key = (var, children)
        if key not in self.intern:
            self.budget -= len(children)
            if self.budget < 0:
                raise Limit
            self.intern[key] = len(self.nodes)
            self.nodes.append(key)
        return self.intern[key]

    def pair(self, op, a, b):
        """Pointwise truth operation. The two operands share the same action variables."""
        if a > b:
            a, b = b, a
        if a == b:
            return a
        if b < 4:
            return TRUTH[op][4 * a + b]
        if a == {"all": 1, "any": 2, "merge": 0}[op]:
            return b
        if a == {"all": 2, "any": 1, "merge": 3}[op]:
            return a
        key = (op, a, b)
        if key not in self.memo:
            self.budget -= 1
            if self.budget < 0:
                raise Limit
            i, left = self.nodes[a]
            j, right = self.nodes[b]
            if i == j:
                branches = tuple(self.pair(op, x, y) for x, y in zip(left, right))
            elif i < j:
                branches = tuple(self.pair(op, x, b) for x in left)
            else:
                branches = tuple(self.pair(op, a, y) for y in right)
            self.memo[key] = self.node(min(i, j), branches)
        return self.memo[key]

    def fold(self, op, children):
        # Folding late variables first makes wide conjunctions linear.
        parts = sorted(set(children), key=lambda j: self.nodes[j][0], reverse=True)
        result = parts[0]
        for child in parts[1:]:
            result = self.pair(op, result, child)
        return result

    def reachable(self, root):
        stack, live = [root], set()
        while stack:
            j = stack.pop()
            if j >= 4 and j not in live:
                live.add(j)
                stack.extend(self.nodes[j][1])
        return sorted(live)

    def _too_wide(self, plan, root, current, actions):
        """Prove a size lower bound for a two-level monotone formula at the middle cut.

        Restrict disjoint crossing clauses to one prefix and one suffix input each.
        Fix all other clauses to the outer operation's identity via an unused input.
        The resulting pairs have three distinguishable prefix choices (unchanged,
        true, false). A suffix can expose any one choice while neutralizing the
        other pairs. Thus m pairs need at least 3**m distinct residual functions.
        A failed search says nothing about width. Always try the normal build then.
        """
        op, children = plan[root]
        if (op not in ("all", "any") or not 20 <= len(self.keys) <= 1024
                or not 10 <= len(children) <= 1024):
            return False
        inner = "any" if op == "all" else "all"
        positions = {k: 1 << i for i, k in enumerate(self.keys)}
        clauses = set()
        for child in children:
            kind, refs = plan[child]
            if kind != inner or not 2 <= len(refs) <= 8:
                return False
            clause = 0
            for ref in refs:
                if ref not in positions or plan[ref][0] != "predicate":
                    return False
                clause |= positions[ref]
            clauses.add(clause)
        for key in self.keys:
            action = actions[key]
            if (action["members"] != [key] or current[key] in (1, 2)
                    or not {1, 2} <= {p[key] for p in action["patterns"]}):
                return False
        prefix = (1 << (len(self.keys) // 2)) - 1
        used, residuals = 0, 1
        for clause in sorted(clauses):
            if clause & used or not (clause & prefix and clause & ~prefix):
                continue
            # Every other clause still needs at least one unassigned input.
            if any(c != clause and c & clause and not c & ~(used | clause) for c in clauses):
                continue
            used |= clause
            residuals *= 3
            if residuals - 4 > self.budget:  # At most four terminal values are free.
                return True
        return False

    def build(self, plan, scope, current, actions):
        if self._too_wide(plan, scope[-1], current, actions):
            raise Limit
        values = {}
        for i, k in enumerate(self.keys):
            item = actions[k]
            for member in item["members"]:
                branches = (int(current[member]), *(int(v[member]) for v in item["patterns"]))
                values[member] = self.node(i, branches)
        for k in scope:
            if k in values:
                continue
            op, children = plan[k]
            if op == "predicate":
                values[k] = int(current[k])
            elif op == "not":
                # Reuse the same factor with the terminal polarities swapped.
                ref = values[children[0]]
                out = dict(enumerate(NEGATE))
                for j in self.reachable(ref):
                    var, arms = self.nodes[j]
                    out[j] = self.node(var, tuple(out[x] for x in arms))
                values[k] = out[ref]
            else:
                values[k] = self.fold(op, (values[x] for x in children))
        return values[scope[-1]]

    def one(self, root, live):
        """Exact action effects along the unchanged path, in a single pass."""
        base = dict(enumerate(range(4)))
        for j in live:
            base[j] = base[self.nodes[j][1][0]]
        out = {}
        while root >= 4:
            i, children = self.nodes[root]
            out[i] = [base[x] for x in children[1:]]
            root = children[0]
        return out

    def information(self, root, live):
        """Sum-product, then propagate prefix mass to get every conditional marginal."""
        dist = dict(enumerate(BASIS))
        for node in live:
            i, arms = self.nodes[node]
            vectors = [dist[c] for c in arms[1:]]
            dist[node] = tuple(math.fsum(p * v[t] for p, v in zip(self.weights[i], vectors)) for t in range(4))
        prefix, mass = {root: 1.}, {}
        for node in reversed(live):
            visit = prefix.get(node, 0.)
            if not visit:
                continue
            i, arms = self.nodes[node]
            if i not in mass:
                mass[i] = [list(dist[root]) for _ in arms[1:]]
            for child, p, cond in zip(arms[1:], self.weights[i], mass[i]):
                if child >= 4:
                    prefix[child] = prefix.get(child, 0.) + visit * p
                for t in range(4):
                    cond[t] += visit * (dist[child][t] - dist[node][t])
        h = entropy(dist[root])
        out = {}
        for i, cond in mass.items():
            gain = h - math.fsum(p * entropy(row) for p, row in zip(self.weights[i], cond))
            out[i] = gain if gain > h * 1e-13 else 0.
        return out

    def guarantees(self, root, live):
        """Universally quantify outcomes before finding minimal action sets.

        The first boolean diagram requires a decision for exactly the selected
        checks. The second requires it for *every superset* too, since replacing
        a conflict is not monotone. No sampled result can reach this function.
        """
        exact = {0: 2, 1: 1, 2: 1, 3: 2}
        robust = exact.copy()
        for j in live:
            i, arms = self.nodes[j]
            chosen = self.fold("all", (exact[x] for x in arms[1:]))
            exact[j] = self.node(i, (exact[arms[0]], chosen))
            chosen = self.fold("all", (robust[x] for x in arms[1:]))
            robust[j] = self.node(i, (self.pair("all", robust[arms[0]], chosen), chosen))

        def minimal(index):
            plans = {1: [0], 2: []}
            for j in self.reachable(index):
                i, (leave, select) = self.nodes[j]
                masks = [x | (1 << i) for x in plans[select]]
                self.budget -= len(masks) + len(plans[leave])
                if self.budget < 0:
                    raise Limit
                plans[j] = _minimal(plans[leave] + masks) if plans[leave] else masks
            return [frozenset(k for i, k in enumerate(self.keys) if mask & (1 << i)) for mask in plans[index]]
        return minimal(exact[root]), minimal(robust[root])


def _residual_entropy(masses, masks):
    """Mass-weighted H(outcome | which readings were available)."""
    if not masks:
        total = math.fsum(masses)
        return total * entropy(p / total for p in masses) if total else 0.
    grouped = {}
    for mask, p in zip(masks, masses):
        grouped[mask] = grouped.get(mask, 0.) + p
    return -math.fsum(p * math.log2(p / grouped[mask]) for mask, p in zip(masks, masses) if p > 0)


def joint_gain(key, decisions, actions, order, budget):
    """I(one action; vector of affected decisions), with nested priority levels.

    Each entry contains a weight and a reduced factor. Merge identical prefixes
    before advancing the next variable. A path can bypass the action entirely,
    in which case the conditional distribution retains its prior on that path.
    """
    from collections import defaultdict

    decisions = sorted(decisions, key=lambda row: -row[0])
    weights = [w for w, _ in decisions]
    roots = tuple(shape[0] for _, shape in decisions)
    factors = [shape[1] for _, shape in decisions]
    variables = {k for nodes in factors for k, _ in nodes}
    prior = actions[key]["probabilities"]
    frontier = {(roots, -1): 1.}
    for variable in sorted(variables, key=order.get):
        following = defaultdict(float)
        ps = actions[variable]["probabilities"]
        for (state, choice), mass in frontier.items():
            budget[0] -= len(state)
            if budget[0] < 0:
                raise Limit
            nodes = [(i, f[j-4][1]) for i, (f, j) in enumerate(zip(factors, state))
                     if j >= 4 and f[j-4][0] == variable]
            if not nodes:
                following[state, choice] += mass
                continue
            budget[0] -= len(ps) * len(state)
            if budget[0] < 0:
                raise Limit
            for index, p in enumerate(ps):
                if p:
                    nxt = list(state)
                    for i, arms in nodes:
                        nxt[i] = arms[index+1]
                    following[tuple(nxt), index if variable == key else choice] += mass * p
        frontier = following

    # For weights 4 and 1 this is 3*I(A;Y1) + I(A;Y1,Y2). A second
    # equivalent claim contributes zero, even with a different identifier.
    # Do not award information for learning that a test failed to return
    # data. Compare outcomes only within the same pattern of missing reads.
    masks = [tuple(row) for row in actions[key].get("no_result_for", ())]
    gain, h = 0., _residual_entropy(prior, masks)
    for end, (hi, lo) in enumerate(zip(weights, [*weights[1:], 0.]), 1):
        if hi == lo:
            continue
        budget[0] -= len(frontier) * (len(prior) + end)
        if budget[0] < 0:
            raise Limit
        bins = {}
        for (state, choice), mass in frontier.items():
            prefix = state[:end]
            if prefix not in bins:
                bins[prefix] = [0.] * len(prior)
            row = bins[prefix]
            if choice == -1:
                for i, p in enumerate(prior):
                    row[i] += mass * p
            else:
                row[choice] += mass
        conditional = math.fsum(_residual_entropy(row, masks) for row in bins.values())
        if h - conditional > h * 1e-13:
            gain += (hi - lo) * (h - conditional)
    return float(f"{gain:.12g}")
