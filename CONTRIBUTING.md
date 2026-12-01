# Contributing to `q2-eco-processes`

Thank you for your interest in contributing to `q2-eco-processes`! We welcome contributions from bioinformaticians, microbial ecologists, developers, and researchers.

---

## 🚀 How to Contribute

### 1. Reporting Bugs
- Search existing [GitHub Issues](https://github.com/LaBiOmicS/q2-eco-processes/issues) to verify the bug hasn't been reported.
- Open a new issue using the **Bug Report** template.
- Include full CLI command invocations, QIIME 2 version, and complete error tracebacks.

### 2. Suggesting Features
- Open an issue using the **Feature Request** template.
- Provide the ecological rationale and the publication that defines the requested method.

### 3. Submitting Pull Requests (PRs)
1. Fork the repository and create a feature branch:
   ```bash
   git checkout -b feature/my-new-feature
   ```
2. Create an official QIIME 2 environment (2026.10 or the 2024.10 amplicon distribution) and install the package in editable mode (see the README, *Installation*):
   ```bash
   conda env update -n qiime2-2026.10 --file environment.yml
   conda activate qiime2-2026.10
   pip install -e . --no-deps
   qiime dev refresh-cache
   ```
3. Write clean, PEP 8 compliant code (`flake8`) and add unit tests under `q2_eco_processes/tests/`.
4. Run unit tests locally using `pytest`:
   ```bash
   pytest
   ```
5. Commit your changes with informative commit messages and push to your fork.
6. Submit a Pull Request targeting the `main` branch.

---

## 📜 Code Style & Testing
- Code formatting follows PEP 8 standards (`flake8`, maximum line length 99).
- Ensure all public functions have descriptive docstrings.
- PRs will only be merged if all GitHub Actions CI checks pass.
- Changes to the null models, betaNTI, RC<sub>bray</sub> or NST must reproduce the R reference implementations; re-run `validation/` and update `validation/RESULTS.md`.
- Record user-visible changes in `CHANGELOG.md`.
