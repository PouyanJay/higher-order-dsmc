# How the paper is built

The record of the builds of the paper: the tools, the commands and what came out. The environment of Python (`.venv`) and the files that LaTeX leaves (`*.aux`, `*.log`, `*.bbl` and the rest) are not kept in the repository; they are made again by the commands below.

## The tools

| Tool | Version |
|---|---|
| TeX Live | 2026 (pdfTeX 3.141592653-2.6-1.40.29, BibTeX 0.99e, latexmk 4.88), with the class `elsarticle` |
| Python | 3.14.5, in an environment made by uv 0.12.3 from `pyproject.toml` and `uv.lock` |
| numpy, matplotlib, pillow | 2.5.5, 3.11.2, 13.0.0 (pinned in `uv.lock`) |
| C compiler | Apple clang 21.0.0, for the drawings of solids (`second/light.c`, compiled on first use into `second/.cache`) |

## The commands

From this folder:

```bash
uv sync
```

```bash
sh second/make.sh
```

draws every figure of version two into `figures-2` and writes its tables into `tex/tables-2` (with `LOOK=0.5` in front, the solids are drawn coarser for a quick look). Then:

```bash
cd tex && latexmk -pdf -interaction=nonstopmode -halt-on-error main-2.tex
```

```bash
cd tex && latexmk -pdf -interaction=nonstopmode -halt-on-error supplement-2.tex
```

Version one is drawn by `uv run python figure_<name>.py` for each of its figures and `uv run python tables.py`, and built from `tex/main.tex` and `tex/supplement.tex` in the same way. The table of all the speeds is written by `uv run python speeds.py`.

## What came out

| File | Pages | Bytes | Built | SHA-256 |
|---|---|---|---|---|
| `tex/main-2.pdf` | 48 | 8014039 | 2026-12-23 12:23 | `7180401f50514745da9f9566f40bef3d7df675eb94f791ca7bcd3ae490f0a7f2` |
| `tex/supplement-2.pdf` | 6 | 393320 | 2026-12-19 22:22 | `601373238ba1d4e967187ed60de48aa0b2d464523e12a8e2348cd6cace3e162b` |
| `tex/main.pdf` | 36 | 10396233 | 2026-12-15 23:10 | `0e71fecdd2ce80d6a7e53b25d0b105dadcef7ec1e77beca3c7b0002e8a5ff5b7` |
| `tex/supplement.pdf` | 4 | 311592 | 2026-12-15 23:10 | `abe6ac0f99e6b977155291b80a6c759660e76470b7550d9ad247e7a1362549d4` |

The times are in the zone of the author (UTC-6). A PDF built again from the same sources has the same pages and text, but not the same bytes, since pdfTeX writes the time of the build into it.

## What was checked before the last build

- The tables of version two, written again into another folder, are the same byte for byte as those in `tex/tables-2` (all 15).
- `speeds.py`, run again, gives `data/speeds.csv` and `data/speeds.md` the same byte for byte.
- `main-2.tex` builds with no undefined reference and no overfull box.
