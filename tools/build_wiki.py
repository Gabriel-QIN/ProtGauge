#!/usr/bin/env python
"""Build the GitHub Wiki content under ``wiki/``.

Run from the repository root::

    python tools/build_wiki.py

The script
  * copies the long-form Markdown guides from ``docs/`` and the repository root
    into flat wiki page names,
  * rewrites intra-repository links to wiki page links,
  * regenerates ``Metrics-Reference.md`` and ``Presets.md`` directly from the
    live metric registry, so the catalogue can never drift from the code.

``wiki/`` is published to the GitHub Wiki by ``.github/workflows/wiki.yml``.
"""
from __future__ import annotations

import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WIKI = ROOT / "wiki"

# source file -> wiki page name
COPY_MAP = {
    ROOT / "docs" / "BEST_PRACTICES.md": "Best-Practices.md",
    ROOT / "docs" / "WORKFLOW_TUTORIAL.md": "Workflow-Tutorial.md",
    ROOT / "docs" / "FAQ.md": "FAQ.md",
    ROOT / "docs" / "adding_metrics.md": "Adding-Metrics.md",
    ROOT / "DESIGN_GUIDE.md": "Design-Guide.md",
    ROOT / "CHANGELOG.md": "Changelog.md",
}

# link rewrites applied to every copied page
LINK_REWRITES = [
    (r"\]\(\.?/?docs/metrics\.md\)", "](Metrics-Reference)"),
    (r"\]\(\.?/?docs/adding_metrics\.md\)", "](Adding-Metrics)"),
    (r"\]\(\.?/?docs/BEST_PRACTICES\.md\)", "](Best-Practices)"),
    (r"\]\(\.?/?docs/WORKFLOW_TUTORIAL\.md\)", "](Workflow-Tutorial)"),
    (r"\]\(\.?/?docs/FAQ\.md\)", "](FAQ)"),
    (r"\]\(\.?/?DESIGN_GUIDE\.md\)", "](Design-Guide)"),
    (r"\]\(\.?/?CHANGELOG\.md\)", "](Changelog)"),
    (r"\]\(\.?/?README\.md\)", "](Home)"),
    (r"\]\(\.?/?examples/RFDIFFUSION_WORKFLOW\.md\)", "](RFdiffusion-Workflow)"),
    (r"\]\(\.?/?examples/RFD_PROTGAUGE_GUIDE\.md\)", "](RFdiffusion-Workflow)"),
    (r"\]\(\.?/?examples/LOCAL_SETUP_GUIDE\.md\)", "](Installation)"),
    (r"\]\(\.?/?examples/README\.md\)", "](Examples)"),
    (r"\]\(\.?/?docs/API\.md\)", "](Python-API)"),
    (r"\]\(\.?/?(?:docs/)?CONTRIBUTING\.md\)", "](Contributing)"),
    # bare filenames, as a safety net for links written without the docs/ prefix
    (r"\]\(metrics\.md\)", "](Metrics-Reference)"),
    (r"\]\(BEST_PRACTICES\.md\)", "](Best-Practices)"),
    (r"\]\(WORKFLOW_TUTORIAL\.md\)", "](Workflow-Tutorial)"),
    (r"\]\(adding_metrics\.md\)", "](Adding-Metrics)"),
    (r"\]\(FAQ\.md\)", "](FAQ)"),
]

ARROW = {"higher_better": "higher is better", "lower_better": "lower is better"}


def rewrite_links(text: str) -> str:
    for pattern, replacement in LINK_REWRITES:
        text = re.sub(pattern, replacement, text)
    return text


def load_registry():
    sys.path.insert(0, str(ROOT / "src"))
    import protgauge

    protgauge.load_metrics()
    return protgauge.get_registry()


def build_metrics_page(registry) -> str:
    specs = sorted(registry.list(), key=lambda s: (s.category, s.name))
    counts = Counter(s.category for s in specs)
    by_category: dict[str, list] = defaultdict(list)
    for spec in specs:
        by_category[spec.category].append(spec)

    lines = [
        "# Metrics Reference",
        "",
        f"ProtGauge registers **{len(specs)} metrics** across "
        f"**{len(counts)} categories**.",
        "",
        "> This page is generated from the live registry by "
        "`python tools/build_wiki.py`. To see what is registered in your own "
        "installation, run `protgauge metrics list`.",
        "",
        "## Categories",
        "",
        "| Category | Metrics |",
        "|---|---|",
    ]
    for category in sorted(counts):
        anchor = category.replace("_", "-")
        lines.append(f"| [`{category}`](#{anchor}) | {counts[category]} |")
    lines += ["| **Total** | **%d** |" % len(specs), ""]

    lines += [
        "## Reading the tables",
        "",
        "- **Direction** - whether a larger or smaller value is better. "
        "Metrics marked `-` are descriptive and have no preferred direction.",
        "- **Requires** - the `EvaluationContext` fields the metric needs. "
        "If a field is absent the metric returns a `missing_input` result "
        "instead of raising.",
        "- **Source** - the upstream tool or publication the implementation "
        "follows.",
        "",
    ]

    for category in sorted(by_category):
        lines += [
            "---",
            "",
            f"## {category}",
            "",
            f"{counts[category]} metrics.",
            "",
            "| Metric | Description | Unit | Direction | Requires | Source |",
            "|---|---|---|---|---|---|",
        ]
        for spec in by_category[category]:
            unit = spec.unit or "-"
            direction = ARROW.get(spec.direction, "-")
            requires = ", ".join(f"`{r}`" for r in spec.requires) or "-"
            source = spec.source or "-"
            description = (spec.description or "").replace("|", "\\|")
            lines.append(
                f"| `{spec.name}` | {description} | {unit} | {direction} | "
                f"{requires} | {source} |"
            )
        lines.append("")

    return "\n".join(lines).rstrip() + "\n"


def build_presets_page(registry) -> str:
    from protgauge.presets import list_presets, load_preset

    lines = [
        "# Presets",
        "",
        "A preset is a named bundle of metrics for a common evaluation task. "
        "Presets can be passed anywhere a metric list is accepted.",
        "",
        "```python",
        "from protgauge import evaluate",
        "",
        "results = evaluate(",
        '    sample_id="design_001",',
        '    structure="design_001.pdb",',
        '    metrics="protein_binder",',
        ")",
        "```",
        "",
        "```bash",
        "protgauge presets",
        "protgauge score predictions/ --preset protein_binder -o results.csv",
        "```",
        "",
        "## Available presets",
        "",
        "| Preset | Metrics | Purpose |",
        "|---|---|---|",
    ]
    names = list_presets()
    for name in names:
        preset = load_preset(name)
        description = (preset.description or "").replace("|", "\\|")
        lines.append(f"| `{name}` | {len(preset.metrics)} | {description} |")
    lines.append("")

    for name in names:
        preset = load_preset(name)
        lines += ["---", "", f"## `{name}`", "", preset.description or "", ""]
        lines.append("| Metric | Registered |")
        lines.append("|---|---|")
        for metric in preset.metrics:
            registered = "yes" if metric in registry else "not in this build"
            lines.append(f"| `{metric}` | {registered} |")
        lines.append("")

    lines += [
        "---",
        "",
        "## Defining your own preset",
        "",
        "```python",
        "from protgauge.presets import Preset, register_preset",
        "",
        "register_preset(",
        "    Preset(",
        '        name="my_screen",',
        '        description="In-house binder triage",',
        "        metrics=(",
        '            "confidence.iptm",',
        '            "interface.bsa",',
        '            "developability.net_charge",',
        "        ),",
        "    )",
        ")",
        "```",
        "",
        "Unregistered metric names inside a preset are skipped with a warning "
        "rather than aborting the run, so a preset stays usable when an "
        "optional backend is not installed.",
        "",
    ]
    return "\n".join(lines).rstrip() + "\n"


def main() -> int:
    if not WIKI.exists():
        print(f"error: {WIKI} does not exist", file=sys.stderr)
        return 1

    registry = load_registry()

    for source, page in COPY_MAP.items():
        if not source.exists():
            print(f"warning: missing source {source}")
            continue
        text = rewrite_links(source.read_text(encoding="utf-8"))
        (WIKI / page).write_text(text, encoding="utf-8")
        print(f"copied  {source.relative_to(ROOT)} -> wiki/{page}")

    metrics_md = build_metrics_page(registry)
    (WIKI / "Metrics-Reference.md").write_text(metrics_md, encoding="utf-8")
    print("generated wiki/Metrics-Reference.md")

    docs_metrics = ROOT / "docs" / "metrics.md"
    docs_metrics.write_text(
        metrics_md.replace("# Metrics Reference", "# ProtGauge Metrics Reference", 1),
        encoding="utf-8",
    )
    print("generated docs/metrics.md")

    (WIKI / "Presets.md").write_text(build_presets_page(registry), encoding="utf-8")
    print("generated wiki/Presets.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
