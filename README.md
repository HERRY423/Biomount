# Biomount
<!-- mcp-name: io.github.HERRY423/biomount -->

**Your agent wrote “fewer than two ClinVar review stars” for `VCV000598618`.**
Biomount shows which record supported the sentence and flags the revision where it stopped being true.
Run this offline with Python 3.9+ from the checkout and open `review.html` to see why the classification stayed the same.

```sh
python -m biomount watch --demo --text --html review.html
```

![Archived ClinVar review showing three field changes and four coverage gaps](https://raw.githubusercontent.com/HERRY423/Biomount/main/docs/watch-demo.png)

[Five-minute study](docs/study.md) · [Three quick examples](docs/stories.md) · [Connect an agent](docs/mcp-agent.md#connect-an-mcp-client) · [Documentation](docs/README.md) · [Scope & guarantees](docs/scope.md) · [中文手册](docs/zh/manual.md)
