# Repository Guidelines

## Project Structure

- `chl_kernel/` contains the importable CHL models and arithmetic utilities. Keep command-line parsing and file I/O outside the kernel.
- `data_generation/` produces DS1 locally. `configs/` provides example configurations.
- `paper_audits/` contains the numerical producers for the whitepaper. `supplemental_audits/` holds supporting analyses and `research_tools/` contains optional utilities.
- `tests/` covers kernel behavior, audits and editorial checks. `docs/whitepaper.tex` contains the manuscript, tables and bibliography. Generated figures go in `docs/figures/`.

## Development and Build Commands

Run commands from the GitHub checkout root. Restore the locked environment with `uv sync --frozen --python 3.13`, then activate `.venv`.

- `python -m pytest -q tests/test_kernel_smoke.py` checks basic kernel operations and row normalization.
- `python data_generation/generate_prime_gap_blocks.py --quick-test --output-dir data/quick_test` exercises the generator on a small example.

For full reproduction, follow [README.md](README.md) and [the reproduction guide](docs/REPRODUCE_V2_0_0.md). Generate DS1 locally and run the numerical producers in order. With audited CSVs available, run `python docs/build_figures.py` followed by `python docs/build_paper.py --keep-log`. The latter requires pdfLaTeX.

## Coding Style and Testing

Use four-space Python indentation, `snake_case` for modules and functions, and `PascalCase` for classes. Follow existing type hints and docstrings. The project specifies no formatter, linter or minimum coverage threshold.

Use pytest with `tests/test_*.py` files and `test_*` functions. Add focused regression tests for changed behavior. For editorial changes, run

```bash
python -m pytest -q tests/test_release_documentation_builders.py tests/test_release_paper_build.py
```

## Scientific Reproducibility

Keep `data/`, `.prime_cache/`, `outputs/` and generated PDFs out of Git. Preserve frozen kernels, parameters and accepted results unless explicitly authorized. Verify W19 claims using the committed E02 summaries. W19 cannot serve as independent validation for changes informed by its results.

## Commits and Pull Requests

Use short imperative subjects such as `Verify table sources against the manuscript`. Include the audit identifier when relevant. Separate editorial and scientific changes. In pull requests, describe the scope, link related issues or audit records, list checks run and disclose any changes to numerical results.
