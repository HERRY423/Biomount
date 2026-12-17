"""Keep repository-only files reachable from a standalone MkDocs site."""

from pathlib import PurePosixPath
import posixpath
import re
from urllib.parse import unquote, urlsplit


def on_page_markdown(markdown, page, config, **kwargs):
    origin = config["repo_url"].rstrip("/")
    directory = posixpath.dirname(page.file.src_uri)

    def rewrite(match):
        target = match[1]
        uri = urlsplit(target)
        if not uri.path or uri.scheme or uri.netloc:
            return match[0]
        path = posixpath.normpath(posixpath.join("docs", directory, uri.path))
        if path.startswith("docs/") and not path.startswith("docs/internal/"):
            if uri.fragment:
                return "](" + target.split("#", 1)[0] + "#" + unquote(uri.fragment) + ")"
            return match[0]
        kind = "blob" if PurePosixPath(path).suffix else "tree"
        return "](" + origin + "/" + kind + "/main/" + path + target[len(uri.path):] + ")"

    return re.sub(r"\]\(([^)\s]+)\)", rewrite, markdown)
