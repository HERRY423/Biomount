"""Recompute or reuse two public aggregate tables from the bundled synthetic RNA studies."""

from pathlib import Path
import platform
import tempfile

from .. import execution
from . import action_oci
from ..local import rna
from ..snapshots import digest

# Canonical descriptors pin ALL file names, parameters and synthetic identities. In
# particular there is no caller-selected program, native executor, object or recipe.
DESCRIPTORS = {
    "c4292a84b0ecd951ed946c7d3c5cbbc9761b5963fb231e8f66f10dafe31512f9",
    "0c3b1db46c1d6a6b08b16b6e230646711d25a0dcd82208421ec151245e32cf2e",
    "6039b8daaa33d02dda6248b74483eda20b1298ea097e26c7f6aaf774bcd7acb5",
}
OUTPUTS = ("differential.tsv", "enrichment.tsv")


def task(path, spec, allowed, engine):
    """Prepare an immutable in-memory copy of the small, fully pinned inputs."""
    params = execution.digest(spec)
    if params not in DESCRIPTORS:
        raise ValueError("RNA builds require one of the bundled synthetic study descriptors")
    source = path.resolve().parent
    inputs = {k: action_oci.read(source / v, limit=65536) for k, v in spec["files"].items()}
    hashes = {k: digest(raw) for k, raw in inputs.items()}
    if execution.digest(hashes) not in allowed[spec["id"]][1]:
        raise ValueError("RNA build inputs differ from the approved public controls")
    impl = execution.claim_kernel()
    action = {"format": "biomount.claim-action.v1", "operation": "rna.permutation.v1",
              "inputs": hashes, "parameters_sha256": params, "study": spec["id"],
              "engine": {**engine, "system": platform.system(), "machine": platform.machine(),
                         "libc": list(platform.libc_ver())},
              "software_sha256": impl.software_sha256, "rules_sha256": impl.rules_sha256}

    def compute():
        with tempfile.TemporaryDirectory() as tmp:
            for role, raw in inputs.items():
                (Path(tmp) / spec["files"][role]).write_bytes(raw)
            data = rna.project(spec, Path(tmp).resolve())
            if data["input_sha256"] != hashes:
                raise ValueError("RNA inputs changed during execution")
            return {name: data["_tables"][name].encode() for name in OUTPUTS}

    def check(files):
        # A signature authenticates bytes. The separate replay option also checks the mathematics.
        sizes = {}
        for name in OUTPUTS:
            text = files[name].decode("utf-8")
            header = "feature_id" if name == "differential.tsv" else "pathway"
            lines = text.splitlines()
            if (not text.startswith("cell_type\t" + header + "\t") or len(lines) < 2 or
                    any(row.count("\t") != lines[0].count("\t") for row in lines[1:])):
                raise ValueError("invalid RNA table or incomplete rows")
            sizes[name] = len(lines) - 1
        return {"result_id": execution.digest({k: digest(files[k]) for k in OUTPUTS}), "rows": sizes}

    return action, OUTPUTS, compute, check
