"""Installed MCP skill resources and their content digests."""

import hashlib
from importlib import resources as pkg_resources


def _load_skills() -> list[dict]:
    root = pkg_resources.files("biomount") / "skills"
    skills = []
    for d in sorted(root.iterdir(), key=lambda p: p.name):
        if not d.is_dir() or not (d / "SKILL.md").is_file():
            continue
        files = []

        def walk(node, rel):
            for child in sorted(node.iterdir(), key=lambda p: p.name):
                r = f"{rel}/{child.name}" if rel else child.name
                if child.is_dir():
                    walk(child, r)
                elif not child.name.startswith("."):
                    text = child.read_text(encoding="utf-8")
                    data = text.encode()
                    files.append({
                        "uri": f"skill://{d.name}/{r}",
                        "text": text,
                        "mimeType": ("application/schema+json" if r.endswith(".schema.json") else
                                     "application/json" if r.endswith(".json") else
                                     "text/markdown" if r.endswith(".md") else "text/plain"),
                        "size": len(data),
                        "digest": "sha256:" + hashlib.sha256(data).hexdigest(),
                    })

        walk(d, "")
        skill_md = next(f for f in files if f["uri"].endswith(f"{d.name}/SKILL.md"))
        fm = _frontmatter(skill_md["text"])
        skills.append({"name": d.name, "uri": f"skill://{d.name}/SKILL.md", "frontmatter": fm, "files": files})
    return skills


def _frontmatter(text: str) -> dict:
    if not text.startswith("---"):
        return {}
    block = text.split("---", 2)[1]
    out = {}
    for line in block.strip().splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip().strip('"')
    return out


SKILLS = _load_skills()


def list_skills() -> list[dict]:
    return [
        {
            "uri": s["uri"],
            "frontmatter": s["frontmatter"],
            "resources": [{"uri": f["uri"], "size": f["size"], "digest": f["digest"], "mimeType": f["mimeType"]}
                          for f in s["files"]],
        }
        for s in SKILLS
    ]
