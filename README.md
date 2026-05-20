# claude-science

A curated pack of scientific skills for [Claude Code](https://claude.com/claude-code). Each skill is a self-contained capability bundle covering a specific computational-biology, genomics, statistics, or scientific-reporting workflow — frontmatter, prose guidance, reference documents, and ready-to-run scripts.

These skills are designed to be installed into a project's `.claude/skills/` directory so Claude can invoke them by name, follow the documented protocols, and run the bundled scripts directly.

## Contents

Skills are grouped by topic. Each lives at `skills/<skill-name>/` with its own `SKILL.md`, optional `references/`, and optional `scripts/`.

| Topic | Skills |
|------|--------|
| **Single-cell transcriptomics** | scrnaseq-scanpy-core-analysis · scrnaseq-seurat-core-analysis · scrna-trajectory-inference · scrna-disease-drug-discovery · cell-cell-communication · spatial-transcriptomics |
| **Bulk transcriptomics** | bulk-rnaseq-counts-to-de-deseq2 · bulk-rnaseq-differential-expression · bulk-omics-clustering · functional-enrichment-from-degs |
| **Epigenomics (ChIP-seq)** | chip-atlas-diff-analysis · chip-atlas-peak-enrichment · chip-atlas-target-genes |
| **Statistical genetics** | genetic-variant-annotation · gwas-to-function-twas · mendelian-randomization-twosamplemr · polygenic-risk-score-prs-catalog · genetic-target-hypothesis |
| **Functional genomics & networks** | pooled-crispr-screens · gene-essentiality · coexpression-network · grn-pyscenic · upstream-regulator-analysis |
| **Proteomics & multi-omics** | proteomics-diff-exp · multi-omics-integration · pathway-enrichment |
| **Clinical & translational** | survival-analysis-clinical · disease-progression-longitudinal · clinicaltrials-landscape · lasso-biomarker-panel |
| **Wet-lab & external APIs** | pcr-primer-design · adaptyv-api |
| **Scientific reporting** | docx-generation · pptx-generation · pdf-report-generation |
| **Methodology & meta-skills** | experimental-design-statistics · data-analysis-best-practices · literature-preclinical · skill-creator |

## Quickstart

```bash
# Clone the pack
git clone https://github.com/001TMF/claude-science.git
cd claude-science

# Copy a single skill into a Claude Code project
cp -r skills/scrnaseq-scanpy-core-analysis /path/to/your-project/.claude/skills/

# Or install the whole pack
cp -r skills/* /path/to/your-project/.claude/skills/
```

Then in Claude Code:

```
> Use the scrnaseq-scanpy-core-analysis skill to QC and cluster this dataset.
```

Claude reads the skill's `SKILL.md`, follows the documented workflow, and runs the bundled scripts.

## What's in a skill

Every skill follows the same shape so they remain interchangeable:

```
skills/<name>/
├── SKILL.md              # Frontmatter + canonical sections (When-to-Use, Inputs,
│                         # Outputs, Clarification Questions, Workflow, Common
│                         # Issues, Suggested Next Steps, References)
├── references/           # Optional. Methodology, troubleshooting, parameter
│   ├── *.md              # tables, deeper guidance the agent can pull in.
├── scripts/              # Optional. Runnable Python / R / shell scripts that
│   ├── *.py              # implement the workflow steps.
│   ├── *.sh
│   └── *.R
```

For the full authoring standard — frontmatter schema, the canonical 14 sections, when to add references, when to add scripts, the 7-point script style guide — see the companion guide repo at https://github.com/001TMF/scientific-agent-skills.

## Per-skill quality bar

Each skill meets these gates:

- YAML frontmatter with `id`, `name`, `display-name`, `short-description`, `category`, `keywords`, `version`, `last-updated`.
- All 7 mandatory canonical sections (When-to-Use with ❌ anti-patterns, Inputs, Outputs, Clarification Questions with `⚠️ CRITICAL: ASK THIS FIRST` on Q1, Common Issues table with ≥10 rows, Suggested Next Steps, References).
- Scripts ship with module docstrings, type hints, argparse `--help`, success verification prints, graceful `ImportError`, `__main__` guard, no hardcoded paths.
- References use canonical terminology and cite primary sources.
- License-compliance table for any third-party packages (commercial use clearly marked).

## License

MIT. See `LICENSE`.

## Contributing

Open an issue or PR. New skills should follow the structure documented at https://github.com/001TMF/scientific-agent-skills.
