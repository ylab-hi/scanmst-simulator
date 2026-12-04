# Contributor Guide

Thank you for your interest in improving this project.
This project is open-source under the [MIT license](LICENSE) and
welcomes bug reports, feature requests, and code changes.
Please follow the [Code of Conduct].

# How to report a bug

Report bugs on the issue tracker.

When filing an issue, make sure to answer these questions:

- Which operating system and Python version are you using?
- Which version of this project are you using?
- What did you do?
- What did you expect to see?
- What did you see instead?

The best way to get your bug fixed is to provide a test case,
and/or steps to reproduce the issue.

# How to request a feature

Request features on the issue tracker.

# How to set up your development environment

You need Python 3.10+ and [uv].

Create the virtual environment (`.venv/`) with runtime and development dependencies:

```console
$ uv sync
```

You can now run an interactive Python session,
or the command-line interface:

```console
$ uv run python
$ uv run scanmst-simulator --help
```

Add or remove dependencies with `uv add <pkg>` / `uv remove <pkg>`
(use `--dev` for development-only tools); this updates `pyproject.toml` and `uv.lock`.

[uv]: https://docs.astral.sh/uv/

# How to test the project

Run the full test suite:

```console
$ uv run pytest
```

With coverage:

```console
$ uv run coverage run -m pytest
$ uv run coverage report
```

Type checking:

```console
$ uv run mypy src
```

Unit tests are located in the _tests_ directory,
and are written using the [pytest] testing framework.

[pytest]: https://pytest.readthedocs.io/

# How to submit changes

Open a pull request to submit changes to this project.

Your pull request needs to meet the following guidelines for acceptance:

- The test suite (`uv run pytest`) must pass without errors and warnings.
- Include unit tests. This project maintains 100% code coverage.
- If your changes add functionality, update the documentation accordingly.

Feel free to submit early, though—we can always iterate on this.

To run linting and code formatting checks before committing your change, you can install pre-commit as a Git hook by running the following command:

```console
$ uv run pre-commit install
```

It is recommended to open an issue before starting work on anything.
This will allow a chance to talk it over with the owners and validate your approach.



[code of conduct]: CODE_OF_CONDUCT.md
