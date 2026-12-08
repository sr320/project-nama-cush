# project-nama-cush

Genomic and epigenomic basis of lake trout (*Salvelinus namaycush*) ecotypes, from eight PacBio HiFi
genomes with native methylation and from public data.

- [Dashboard](https://sr320.github.io/project-nama-cush/): phases, HiFi fish, public reads on gannet and
  whether the lake charr pangenome data have been released. Rebuilt by `scripts/build_dashboard.py`
  (`.github/workflows/pages.yml`) on every push to `main` and every three hours. Preview locally with
  `python3 scripts/build_dashboard.py` then `python3 -m http.server --directory site`.
- [Ask nama cush](https://sr320.github.io/project-nama-cush/ask.html): a chat page that answers questions from the
  dashboard's data and the plan. The service behind it is in `chat/`; see [chat/README.md](chat/README.md).
- [Hypothesis map](https://sr320.github.io/project-nama-cush/hypotheses.html): speculation on how the four key
  regions might act on fat, growth, depth and parasite defence, with a test for each link. Hand-written
  (`site/hypotheses.html`); update it by hand when the key results in `data/findings.yaml` change.
- [PLAN.md](PLAN.md): questions, data, analyses, compute and order of work.
- `data/phases.yaml`: edit `status` and `note` here as work moves; the dashboard reads it.
- `data/data_host.yaml`: where the large files live on gannet. Nothing large is committed.
