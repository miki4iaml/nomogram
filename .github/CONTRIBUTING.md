# Contributing to nomogram

**English** | [Français](CONTRIBUTING.fr.md)

Thank you for your interest. This guide covers setup, checks, commands,
the path of a contribution, releasing and the rationale of the settled
decisions. Coding and architecture rules live in
[AGENTS.md](../AGENTS.md), which applies to humans and coding agents
alike.

## Ways to contribute

From the lightest to the most involved; all of them are welcome.

1. **Point to a reference to integrate.** A citation, a DOI or a link is
   enough: the reference is read, checked and encoded for you.
   [Open a "Reference to integrate" issue](https://github.com/miki4iaml/nomogram/issues/new?template=reference_proposal.yml).
2. **Bring information or report a problem about an existing catalog
   entry**: a coefficient, a validity domain, an attribution, a
   temperature scale, a notation, the verification of a reference still
   marked `to-confirm`.
   [Open a "Catalog entry" issue](https://github.com/miki4iaml/nomogram/issues/new?template=catalog_entry.yml).
3. **Propose a formula**, either through an issue (LaTeX is fine,
   [open a "Formula proposal" issue](https://github.com/miki4iaml/nomogram/issues/new?template=formula_proposal.yml)), or
   directly in the catalog format by pull request: see
   [Writing a catalog entry](../docs/catalog.md).
4. **Contribute code**: setup, checks and workflow below.

Whatever the path, a formula enters the catalog with its source, units
and validity domain; a detail is marked `verified` only once read in
the source itself.

## Rights of sources

A formula is cited; the document that gives it keeps its own rights.
These rules bind every contributor, whatever the tool used:

- **Licensed standards** (ISO, AFNOR...) are never reproduced: the
  catalog cites their equations and constants, never their tables or
  excerpts.
- **No source document is redistributed**, neither in the repository
  nor in the package: a reference gives its title, its DOI or its link.
- **Text and data mining**: before a document is processed by a coding
  agent or another automated tool, check it for a clause forbidding
  text and data mining or processing by artificial intelligence; a
  document that carries one is not processed that way.
- **Protections against robots and paywalls are never circumvented.**
- **Copyright notices are respected**: a formula is cited, a quotation
  stays short and within what the notice allows, the document is not
  reproduced.

## Comparisons in the documentation

When a page, a figure or a table compares formulations, the reference of
the comparison is one that an institution designates, chosen after a
review of the literature. The page lists the formulations in use and the
institutions that designate them, and says where they differ or
contradict one another, as the
[rosetta stone of the vocabulary](../docs/rosetta.md) does for terms.
The reference of a trade (WMO for meteorological measurements) is not
taken by default: it is first compared with standards of wider scope
(ISO, IAPWS...), and the page states where they disagree. The reference
is checked to be within its validity domain at the points compared. A
formulation an instrument maker uses is not the reference; when one is
shown, the text names the institution's reference first.

Each formulation is then given by its signed deviation from the
reference ("deviates from the reference by +2.1 %"), never by a
judgement such as "too strong": the reference is only the point of
comparison, and a simplification a source assumes is not an error.

## Prerequisites

- Python 3.12 or later.
- [uv](https://docs.astral.sh/uv/). It is required: the ruff, mypy and
  pytest hooks run through `uv run --frozen`, so they use exactly the
  versions locked in `uv.lock` (a single source of versions, locally
  and in CI). Without uv, these hooks fail.
- A commit signing key (see below).

## Setup

```
uv sync --all-extras
uv run pre-commit install
```

The first command also installs the optional extras (`viz`), which the
tests cover. The second command installs the hooks at all three stages
(pre-commit, commit-msg, pre-push).

The development group also brings jsonschema: the tests check the
documents of `nomogram.graph` against a copy of the JSON schema of
the format `protee-node-link/0` (`tests/data/`), whose digest they
check. protee, which owns the format and draws the graph figures of
the documentation, is no dependency, not even a development one: the
figures are drawn outside the lock (see [Commands](#commands)).

## Adding a dependency

No dependency is added without the maintainer's explicit approval
(AGENTS.md). A proposal measures rather than assumes (metadata on PyPI,
`uv tree`, a trial with `uvx` or `uv run --with`, without changing the
project) and covers:

1. **Need**: does the standard library, or a package already in
   `uv.lock`, suffice? If so, stop there.
2. **Licence**: the SPDX expression of its metadata, compatible with
   BSD-3-Clause; a strong copyleft is stated explicitly.
3. **Cost**: its transitive dependencies and its size, against the
   structural constraint: the core installs on an offline workstation,
   without heavy dependencies.
4. **Portability**: wheels, or pure Python, for Windows, Linux and
   macOS, and for every Python version of the CI matrix.
5. **Health and security**: recent activity, number of maintainers,
   security advisories (OSV), publisher; for a GitHub Action, a
   verified publisher and a pin by commit SHA.
6. **Placement**: the core, avoided unless strongly justified; an
   extra, imported lazily inside the functions that need it, with an
   explicit message when it is missing; the `dev` group for tooling,
   preferably through a local `uv run --frozen` hook, so that `uv.lock`
   stays the single source of versions.
7. **Alternatives**: at least one, with its advantages and constraints.

Once approved: `uv add`, with `--dev` or `--optional <extra>` as placed,
and an explicit lower bound; `uv.lock` shows only the expected package
and the transitive ones announced; a `CHANGELOG.md` entry if the change
is visible to users.

## Local checks

| Stage | Checks |
|---|---|
| pre-commit | file hygiene (whitespace, end of file, LF line endings, BOM, YAML, TOML, merge conflicts, large files), private keys, no direct commit to `main` or `develop`, `ruff check --fix` and `ruff format`, codespell (spelling), zizmor (workflow security audit), gitleaks, nbstripout, anonymity, image metadata, hidden characters and local-only files |
| commit-msg | anonymity of the message, Conventional Commits, ASCII-only subject |
| pre-push | strict mypy, pytest |

In VS Code, the "Quality gates" task runs ruff
check, ruff format --check, mypy and pytest in sequence.

### Anonymity

You do not need to be an expert to stay anonymous here: one command
sets it up, and the hook then checks every commit for you.

**Why.** Personal details leak into public repositories more easily
than one thinks: your home directory in a path copied from a terminal
or a notebook output, your employer's email domain, a project codename,
your legal name in a comment or in a file's metadata. Once pushed, they
stay in the history.

**How it works.** The `scripts/check_anonymity.py` hook rejects a
commit when a file content, a file path or the commit message matches
a *deny pattern*. It applies:

- generic patterns, versioned here (home directory paths);
- your personal patterns, read from a file that lives **outside** the
  repository, so that the list itself is never published.

The hook reports `file:line` only and never prints a pattern.

**Set it up in one command** (from the repository root):

```
uv run python scripts/check_anonymity.py --init
```

It creates `~/.config/anonymity/deny-patterns.txt` (under
`$XDG_CONFIG_HOME` if set), with instructions and commented examples.
Edit it to list what you want to keep private. Without this file, the
hook warns and applies the generic patterns only.

**One list for all your repositories.** The names belong to the tool,
not to this project: any repository using this hook reads the same
file, so you maintain your list once. To add project-specific patterns
(a client's codenames, the name of another account you keep separate),
set the `ANONYMITY_DENY_PATTERNS` environment variable to several
files, separated like `PATH` (`;` on Windows, `:` elsewhere), for
example `~/.config/anonymity/deny-patterns.txt;~/.config/anonymity/client.txt`.
Every listed file must exist: a typo fails the hook instead of being
silently skipped.

**Patterns for one repository only.** The environment variable applies
to every repository. To add a list for this repository only, write its
path in `.git/anonymity-deny-patterns` (inside the git directory, so
never committed): one path per line, absolute or relative to the
repository root, for example `../my-private-notes/nomogram-patterns.txt`.
The same rules apply: the file must exist and stay outside the
repository.

**Your personal folder.** A `_priv/` folder at the repository root is
ignored by git: keep your personal notes, analyses or assistant files
there, and back them up as you wish. Never put a patterns file in it:
patterns files must stay outside the repository.

**Writing good patterns.** One regular expression per line,
case-insensitive; blank lines and `#` comments are ignored.

- `\b` marks a word boundary: `\bdoe\b` matches "Doe" but not "Doerr".
- Escape dots: `example\.org` (a bare dot matches any character).
- No Unicode normalization: list accented and unaccented variants,
  for example `h[eé]l[eè]ne`.
- Do not list your public pseudonym if it appears on purpose in the
  repository (author field, URLs): every commit would be rejected.
- Avoid nested quantifiers such as `(a+)+`: they can make the hook
  hang.

**The list protects itself.** A patterns file inside the repository is
refused. The file created by `--init` starts with a marker line, and
any file containing it is rejected, even in CI: a copy of your list
cannot be committed by mistake. Keep that line; a partial copy without
it is not detected.

**Images and PDFs.** An image carries no metadata at all: the
`scripts/check_image_metadata.py` hook refuses text, EXIF (with the
place a photograph was taken), XMP, IPTC, comments, timestamps and
colour profiles, and any block it does not know, in PNG, JPEG, GIF,
WebP and SVG; other formats are refused as not checked. The message
names the block, never its contents. A PDF keeps its metadata (the
official authors of a reference): the anonymity hook searches it,
decompressed when it sits in a compressed stream.

**What the hook does not cover.** Compressed contents (docx, the pages
of a PDF), history that was already pushed, branch and tag names, and
anything typed on GitHub itself: pull request titles and descriptions,
issues, comments. Reread those before posting. The hook can also be
skipped locally (`git commit --no-verify`); CI then still applies the
generic patterns and the marker check, but never your personal ones,
which stay on your machine by design.

## Commands

```
uv sync --all-extras                       # environment
uv run pytest                              # tests
uv run coverage run -m pytest && uv run coverage report   # coverage
uv run ruff check --fix && uv run ruff format
uv run mypy                                # strict typing
uv run --isolated --python 3.13 --all-extras pytest   # reproduce CI
uv run --isolated --resolution lowest-direct --all-extras pytest   # lower bounds
uv run python docs/examples/graph_documents.py   # documents of the graph figures
uv run --isolated --with "protee[viz]==0.5.0" python docs/examples/graph_figures.py docs/images
```

`--isolated` matters for the commands that reproduce CI and the lower
bounds: without it, `uv run` re-locks `uv.lock` with the requested
resolution and replaces the project's `.venv`. For the graph figures,
`--with` keeps protee out of the project's `.venv`, and `--isolated`
draws them in a fresh environment of the project rather than in the
local `.venv`.

The graph figures of the documentation are drawn by protee from the
documents of `docs/examples/data/graphs/`. When a test reports one of
them out of date, run the last two commands in that order; run the
last one alone when the version of protee changes, written in the
command and in `docs/examples/graph_figures.py`. Graphviz measures
text with the fonts of the workstation: draw them always on the same
workstation, so that their differences from one version to the next
are those of their content.

## Contribution workflow

1. Create a branch from `develop` (the default branch), prefixed with
   its Conventional Commits type, for example `feature/humidity`.
2. Signed commits, Conventional Commits format, ASCII-only subject:
   `feat: add the Magnus formula`.
3. Open a pull request against `develop`. Its title follows the same
   format: it becomes the commit message on squash merge.
4. CI must be green. Required checks:
   - `quality`: the hooks above, on the whole repository;
   - `tests`: Ubuntu and Windows × Python 3.12 and 3.13;
   - `signatures`: every commit of the pull request is signed and
     verified.
5. The branch must be up to date with `develop` before merging.

### Signing commits

With an SSH key (the simplest option):

```
git config gpg.format ssh
git config user.signingkey ~/.ssh/my_key.pub
git config commit.gpgsign true
```

Then add the public key to GitHub as a *Signing key*
(Settings → SSH and GPG keys). Your commits should show the
"Verified" badge. A GPG key works too.

## Releasing

For the maintainer, in this order:

1. For a minor version, a pull request beforehand re-extracts
   `semantics.json` from the latest official releases of QUDT and CF
   (`scripts/extract_semantics.py`), each recorded with its version;
   patch versions keep the extract. A kind or a unit that a new QUDT
   release defines replaces the local one in the same pull request,
   with a CHANGELOG entry. The same pull request checks the pull request
   of each provisional kind (`LOCAL_KINDS`): merged and released, QUDT's
   kind replaces it, under QUDT's name and definition, with a "Changed"
   entry naming both; merged but in no release yet, it stays, its pull
   request recorded as merged, until the release that holds it; closed
   without merge, the kind is removed or reworked; still open, it stays.
2. Pull request against `develop` (squash): version bump in
   `pyproject.toml` and `CITATION.cff`, `[Unreleased]` section of
   `CHANGELOG.md` turned into `[x.y.z] - date`, titled
   `chore: release x.y.z`. The documents of the graph figures name the
   version that writes them: write them again after the bump
   (`uv run python docs/examples/graph_documents.py`; a test checks
   it). The same pull request brings
   `docs/security-and-compliance.md` up to date: the date, the version
   assessed, the dependency versions, the number of tests and the
   coverage, the alerts handled, the checklist; and `README.md` with
   `README.fr.md`, for what the version adds that their readers should
   know: features, examples, the figures and counts they state.
3. Pull request `develop` → `main`, merged with a merge commit (the
   only exception to squash: `main` must hold the exact history of
   `develop`, otherwise both branches diverge at every release). No
   CI runs for it: the rules of `main` require the checks that the same
   commit passed on `develop`. Open it as soon as step 2 is merged,
   while the rehearsal runs, and merge it once both are green. GitHub
   shows it as out of date until these checks are green: there is
   nothing to update. Checks count for seven days; after that, run
   those of `develop` again.
4. Before tagging, check locally: `uv build` then
   `uvx --from twine twine check --strict dist/*`.
5. Signed tag `vx.y.z` on `main`, then publish a GitHub release from
   it, its notes the `CHANGELOG.md` section of the version, with links
   made absolute: `python scripts/absolute_links.py rewrite --repo
   miki4iaml/nomogram --ref vx.y.z notes.md`. The release workflow
   (`.github/workflows/release.yml`) checks that the tag matches the
   project version, makes the links of the README absolute at the tag
   (PyPI shows it outside the repository), builds once, checks that no
   relative link is left, attests the build provenance and the CycloneDX
   SBOM, and publishes exactly those files to PyPI through Trusted
   Publishing (OIDC, no stored token), after approval of the protected
   `pypi` environment.
6. Verify both attestations of the wheel and of the sdist: the build
   provenance, `gh attestation verify <file> --repo miki4iaml/nomogram`,
   and the SBOM, the same command with
   `--predicate-type https://cyclonedx.org/bom` (without it, only the
   provenance is checked).

Rehearsal: run the release workflow manually (`workflow_dispatch`). It
publishes a unique `x.y.z.devN` version to TestPyPI without creating a
release. Never publish a GitHub release just to test: each published
release also archives a permanent Zenodo DOI.

## Settled decisions

The decisions [AGENTS.md](../AGENTS.md) states in one line, with their
rationale.

- **CI matrix**: complete and blocking, Ubuntu and Windows × Python
  3.12 and 3.13. Portability and `requires-python >=3.12` are promises
  made to the package's users; a non-blocking cell ends up ignored and
  the promise stops being checked. This choice follows from the
  package profile — pure Python, light dependencies, diverse target
  audiences — which makes integration cheap and portability a real
  concern. Do not align this matrix with that of a heavier repository
  for the sake of uniformity: the package profile decides. The Python
  versions in bugfix that the matrix does not cover yet (3.14 and 3.15
  in December 2026) are tested apart, monthly and on demand, by the
  `python-bugfix.yml` workflow: neither required nor run on pull
  requests, it promises nothing and does not grow the CI; it warns
  ahead of the version the matrix will take next, and its failures are
  looked at with the monthly Dependabot updates. The matrix runs on
  every pull request, without coverage, then on `develop` after each
  merge, with coverage; `main` receives commits already tested on
  `develop` and runs nothing again.
- **Contributor signatures**: a squash merge produces a commit signed
  by GitHub, which hides the commits of the pull request; the
  `signatures` CI job therefore requires each of them to be signed and
  verified.
- **`.vscode` partly versioned**: `settings.json`, `extensions.json`
  and `tasks.json` are shared (ruff and mypy from the environment,
  recommended and unwanted extensions, "Quality gates" task); the
  rest of the folder stays local. The interpreter is not set: the
  Python extension discovers `.venv` on its own. Do not reintroduce
  `python.defaultInterpreterPath` pointing to a folder: the Python
  extension resolves it for itself only, but passes it raw to the ruff
  and mypy extensions, which fail to launch it. An executable path
  would be OS-specific.
- **mypy at pre-push**: deliberate overlap with CI, so that failures
  happen locally rather than after the push. Keep an eye on push time.
- **Coverage**: branch coverage measured with coverage.py (no
  pytest-cov); an 80 % floor is enforced in every cell of the CI test
  matrix, the common target (Codecov's usual recommendation; Google's
  guideline rates 75 % commendable, 90 % exemplary). The pre-push hook
  and the pull requests run plain pytest to stay fast; coverage is
  measured on `develop` after each merge, where the floor blocks the
  next release, since `main` requires these checks.

## Security

Never report a vulnerability in a public issue: follow the
[security policy](SECURITY.md), which uses GitHub's private
vulnerability reporting.

## Code of conduct

This project follows the [Contributor Covenant](CODE_OF_CONDUCT.md).
By participating, you agree to uphold it.

## Coding agents

This project uses coding agents; every contribution made with them is
signed by a human contributor, who answers for it, and accepted before
it is merged: on reading its diff, or against acceptance criteria that
contributor set beforehand (checks green, scope respected, text clear).
No tool attribution is added to commits
or pull requests: the human signature commits the contributor,
whatever the tool used.

Instruction files of coding agents are reviewed as code. AGENTS.md is
the only one tracked, at the root: the `check-integrity` hook refuses
an AGENTS.md in a subfolder, the instruction files of other tools
(`GEMINI.md`, `.cursorrules`, `.github/copilot-instructions.md`...),
files that stay local (`CLAUDE.md`, `.claude/`, `.mcp.json`) and hidden
characters (zero-width, bidirectional, tags, variation selectors,
control characters). A maintainer reads a pull request from someone else
as a diff, on GitHub or with `gh pr diff`, and never checks it out in a
working tree where a coding agent runs: the agent would load the
instructions it brings. `.github/CODEOWNERS` lists the paths whose
changes need the maintainer's review.

## License

By contributing, you agree that your contribution is published under
the project's [BSD-3-Clause](../LICENSE) license.
