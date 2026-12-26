# Biomount
<!-- mcp-name: io.github.HERRY423/biomount -->

**Find the hypotheses worth reopening when new biological evidence arrives.**

Biomount keeps measurements, rules and their sources together. Replay the same rules on a new release to see what gained support, what failed and where sources disagree. See which missing observation could resolve several claims at once. Give a second agent the evidence to check each result.

[Run the discovery radar](docs/discovery.md) · [Screen costly checks](docs/planning.md) · [Check an agent handoff](docs/agent-handoff.md) · [Connect an agent](docs/mcp-agent.md#connect-an-mcp-client) · [Documentation](docs/README.md) · [中文手册](docs/zh/manual.md)

[Download Biomount 0.5.0](https://github.com/HERRY423/Biomount/releases/tag/v0.5.0) · [Install the wheel](docs/quickstart.md#using-a-released-wheel)

### Review an existing report with 0.5.0

After installing the wheel or from this checkout, run the offline example and open `draft/review.html`. The same label change breaks a strict rule while a broader rule still holds.

```bash
python -m biomount review --demo --out draft
```

[Link your own report](docs/report-review.md) with `bm review paper.md variants.vcf results.tsv --out first`. Inspect proposed checks, save decisions and run `bm review --update first --decisions reviewed.json --out approved`. A later update takes replacement files in the same order. The private folder includes the original report and full evidence files.

[Preview a table](docs/table-import.md) with `bm review paper.md supplement.xlsx --preview --out prep`. Check the original cells, order of comparison and units before importing. CSV, TSV and JATS XML also work. Try `python examples/report-review/published_correction.py example` to compare the 12 count positions in a published correction.

The [statement review](docs/report-review.md#check-a-statement) checks direction and scope alongside the measured fields. Try `python examples/report-review/walkthrough.py work` after installation. Open `work/edited/review.html` to see why two passing numbers can accompany a contradicted sentence. [Connect an agent](docs/report-review.md#connect-an-agent) to the pinned report with `bm review --serve DIR --expect PIN`.

Run `python examples/report-review/corrections.py edits` to [audit a reader's answers](docs/report-review.md#attach-evidence-to-an-answer) and [recheck a suggested edit](docs/report-review.md#select-a-correction). Open `edits/draft/review.html` to see the evidence for each proposed change. Compare `edits/revised/report.md` with the original. Only the selected sentence changes. The revised checks need individual review before citation.

### Find the exact line to check

Run the offline example with Python 3.9+ from this checkout or after installing the 0.5.0 wheel.

```bash
python -m biomount radar --demo
```

Start with the retracted reference and the two changed ClinVar classifications. Follow the notice link or jump to a file and line. For your own files, use `bm radar paper.bib cohort.vcf deseq2.tsv` after installation. The bundled index keeps the scan local.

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
