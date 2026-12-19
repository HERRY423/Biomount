# Biomount
<!-- mcp-name: io.github.HERRY423/biomount -->

**Find the hypotheses worth reopening when new biological evidence arrives.**

Biomount keeps measurements, rules and their sources together. Replay the same rules on a new release to see what gained support, what failed and where sources disagree. See which missing observation could resolve several claims at once. Give a second agent the evidence to check each result.

[Run the discovery radar](docs/discovery.md) · [Screen costly checks](docs/planning.md) · [Check an agent handoff](docs/agent-handoff.md) · [Connect an agent](docs/mcp-agent.md#connect-an-mcp-client) · [Documentation](docs/README.md) · [中文手册](docs/zh/manual.md)

[Download Biomount 0.4.0](https://github.com/HERRY423/Biomount/releases/tag/v0.4.0) · [Install the wheel](docs/quickstart.md#using-a-released-wheel)

### Find the exact line to check

From this checkout, run the offline example with Python 3.9+. The current checkout adds this command after the 0.4.0 release.

```bash
python -m biomount radar --demo
```

Start with the retracted reference and the two changed ClinVar classifications. Follow the notice link or jump to a file and line. For your own files, use `bm radar paper.bib cohort.vcf deseq2.tsv` after installing the checkout. The bundled index keeps the scan local.

[Choose a comparison window](docs/radar.md) · [Review five types of evidence](docs/claim-packs.md) · [Run a blinded comparison](docs/bioclaimbench-v2.md)

### Try two archived ClinVar releases

Run this offline from the checkout with Python 3.9+. One previously missing record now matches the requested label, another no longer matches and a third reports conflicting classifications.

```bash
python -m examples.discovery.demo --out screen
python -m biomount watch --locked screen/biomount.lock --radar --html radar.html
```

Open `radar.html` to compare the measurements and see which results a receiving agent can use.

### Find the two paragraphs that need an edit

Run `python -m examples.discovery.living --out note` from this checkout. Compare `note/original/report.md` with `note/revised/report.md`. A change from one review star to two updates five paragraphs and flags just two interpretations for review.

[Compile a living report](docs/living-reports.md) · [Exchange signed A2A facts](docs/signed-facts.md)

### Trace a sentence back to the record

An agent wrote “fewer than two review stars” for `VCV000598618`. Open `review.html` to see when that sentence stopped matching ClinVar even as the classification stayed the same.

```sh
python -m biomount watch --demo --text --html review.html
```

![Archived ClinVar review showing three field changes and four coverage gaps](https://raw.githubusercontent.com/HERRY423/Biomount/main/docs/watch-demo.png)

[Five-minute study](docs/study.md) · [Three quick examples](docs/stories.md) · [Scope & guarantees](docs/scope.md)
