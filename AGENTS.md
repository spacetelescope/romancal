# AGENTS.md — romancal

Operating manual for coding agents that assist **human** contributors to
[spacetelescope/romancal](https://github.com/spacetelescope/romancal).

Humans own commits, PRs, review replies, and merges. Agents draft and implement
under supervision. Do not invent process that conflicts with the docs below.

## Purpose (Phase 0 / discussion baseline)

This file is the **v1 always-on baseline** for agent behavior in romancal. It is
meant to start maintainer agreement on general and cross-repo rules (targeting
build **B26** and related SCSB agent planning), not to ship specialist role
agents yet.

Keep it **short, human-curated, and non-inferable**. Prefer linking authoritative
human docs over restating them. Delete any rule that would not change agent
behavior if removed. Do not auto-generate bulk content into this file.

**How to check that it helps (lightweight):** run a typical agent task with and
without this file in context (e.g. a small step change that touches metadata or
STCAL arrays) and confirm the agent (1) links existing docs instead of inventing
process, (2) stops/asks on RAD/RDM/STCAL contract risks, and (3) runs targeted
tests rather than full CI. Quantified evals can follow once Phase 0 content is
agreed.

## Authoritative docs (read / link; do not duplicate)

| Doc | Use for |
|---|---|
| `AI_POLICY.md` | Allowed tools, disclosure, no autonomous bots, human accountability |
| `CONTRIBUTING.md` | Env setup, branches, pre-commit, multi-repo dependency edits |
| `TESTING.md` | Unit vs `--bigdata` / `--slow` / regtests |
| `README.md` | Install, CRDS, running the pipeline |
| `CODE_OF_CONDUCT.md` | Community norms |
| `.github/pull_request_template.md` | PR checklist, changelog, AI disclosure |
| https://roman-pipeline.readthedocs.io | User-facing pipeline behavior |

If this file and those docs disagree, **those docs win**. Update this file rather
than papering over drift.

## Stack (do not guess)

- Python package: `romancal` (Nancy Grace Roman WFI calibration)
- Python: `>=3.12,<3.15` (dev examples often use 3.13)
- Important deps: `roman_datamodels`, `stcal`, `stpipe`, `romanisim`, `asdf`, `crds`, `gwcs`, Astropy/NumPy stack
- Style enforcement: `pre-commit` + `ruff` (`.pre-commit-config.yaml`, `.ruff.toml`)
- Tests: `pytest` (unit by default; `@pytest.mark.bigdata` / `--bigdata` for large data)
- Changelog: towncrier fragments in `changes/` (`towncrier.toml` → `CHANGES.rst`)
- Platforms: Linux and macOS; native Windows unsupported (WSL only)

## Repository map

- `romancal/<step>/` — calibration steps (e.g. `dq_init`, `ramp_fitting`, `tweakreg`)
- `romancal/<step>/tests/` — unit tests colocated with the step
- `romancal/pipeline/` — multi-step pipelines
- `romancal/datamodels/` — local helpers (schemas/types often live in **roman_datamodels**)
- `romancal/regtest/` — regression tests (large data; not default local runs)
- `romancal/scripts/` — CLIs
- `docs/` — Sphinx documentation
- `changes/` — news fragments for releases
- `.github/` — Actions, PR template, CODEOWNERS

## Commands (verbatim; prefer these)

Use documented entry points only. Do not hunt the PATH for alternate tools or
invent CI-equivalent matrices unless debugging CI.

### Development environment

```shell
mamba create -n romancal_dev_env python=3.13
mamba activate romancal_dev_env
pip install -e ".[dev]"
pre-commit install
```

`uv` / `venv` is fine if the human already standardized on it. Do not switch
package managers mid-task.

### Lint / format (local, before handoff)

```shell
pre-commit run --all-files
```

Do not run ad-hoc global formatters. Ruff runs via pre-commit with repo config.

### Unit tests (default inner loop)

```shell
pip install -e ".[test]"    # if needed
pytest
pytest romancal/<package>/tests/
pytest path/to/test_*.py
pytest -k name_substring
pytest -s                   # show prints while debugging
```

### Opt-in heavy tests (only when required or explicitly requested)

```shell
# STScI network + Artifactory access required
TEST_BIGDATA=https://bytesalad.stsci.edu/artifactory pytest --bigdata

pytest --slow

# Full local regtest invocation (prefer the RegressionTests workflow for PRs)
pytest --bigdata --slow romancal/regtest/
```

PR regression runs: follow
https://github.com/spacetelescope/RegressionTests/blob/main/docs/running_regression_tests.md

**Never** okify / update truth files without explicit human direction **and**
reviewer approval.

### CRDS (runtime; no secrets in git)

```shell
export CRDS_SERVER_URL=https://roman-crds.stsci.edu
export CRDS_PATH=$HOME/data/crds_cache/   # large local cache off-network
# optional: export CRDS_CONTEXT=roman_XXXX.pmap
```

Do not commit CRDS caches, credentials, or reference files.

## Git and pull requests

### Branching and PR targets

- Branch from current `main` (via the human’s fork/upstream setup).
- **Naming template:** `<type>/<short-description>` where `<type>` is one of
  `feature`, `fix`, `docs`, `test`, `refactor`, or a ticket id prefix when the
  human uses one (e.g. `RCAL-1234-short-slug`, `fix/ramp-fit-nan`).
- Open PRs **into** `main` from a topic branch. **Never** open a PR whose *head*
  is `main`, push commits onto `main`, or force-push `main`.
- Do not create branches named `main`, `master`, or release tags unless the human
  explicitly asks.

### Rebase and history

- Prefer GitHub “Update branch” (merge commit or rebase UI) when the PR is only
  behind `main` and has no conflicts.
- **Do not rewrite rebase/history tooling or shared git config** (hooks,
  rerere, global aliases, other people’s branches).
- Do not run interactive rebase, `git rebase`, `git filter-branch`, `git reset
  --hard`, or force-push unless the human explicitly requests it for **their
  own** topic branch.
- After an approved rebase of the human’s topic branch, force-push only that
  branch (`git push --force-with-lease`), never `main` or shared branches.
- If the branch has conflicts, stop and ask; do not mass-resolve by deleting
  upstream changes.

### Checks before handoff (not a full CI clone)

- Run **targeted** unit tests for touched code + `pre-commit run` (or
  `--all-files` before PR handoff).
- Do **not** re-run the entire CI matrix locally (full tox envs, multi-OS jobs,
  coverage upload, dependabot-style sweeps) unless debugging a CI failure.
- Lint/format only via repo `pre-commit` / ruff config—not ad-hoc `ruff` flags,
  black, isort, or other formatters CI does not use.
- Full `pytest` without path filters is optional for small changes; prefer the
  narrowest failing-relevant suite while iterating. Heavy flags (`--bigdata`,
  `--slow`, regtests) only when required or requested.

### PR contents

- Draft PRs against `.github/pull_request_template.md`:
  - request a **specific** reviewer
  - build milestone when applicable
  - user-facing API/behavior → news fragment(s) under `changes/`
  - non-user-facing → note `no-changelog-entry-needed` for the human to label
  - tests/docs updates as needed
  - link regression job when required
  - fill **Generative AI Usage Disclosure** (tools + how used, or “No genAI tools used”)
- Do **not** open, comment on, approve, or merge issues/PRs autonomously. Prepare text for the human.

### Changelog fragments

```shell
echo "Short user-facing summary." > changes/<PR#>.<type>.rst
```

`<type>` must exist in `towncrier.toml` (step name, `breaking`, `associations`,
`other`, …). Behavior breaks also need `changes/<PR#>.breaking.rst`.
See `changes/README.md`.

## Multi-repo changes (RAD / RDM / STCAL / friends)

Romancal is not a monorepo. Coupled packages commonly include:

| Short | Repository / package | Typical ownership |
|---|---|---|
| **RDM** | `roman_datamodels` | Roman datamodel schemas, attributes, units, ASDF |
| **RAD** | `rad` (Roman ASDF extensions / schemas ecosystem as used by RDM) | Schema-level definitions; what is required vs optional |
| **STCAL** | `stcal` | Shared calibration algorithms (often JWST+Roman) |
| — | `stpipe` | Step/pipeline infrastructure |
| — | `romanisim` | Simulation inputs/products for tests and development |

Before finishing a romancal-only change, run this **cross-repo impact check**
(mentally or in the handoff report). If any answer is “yes”, **stop and ask**
before editing other repos or assuming RCAL-only is enough:

1. **Schema / model shape** — New or renamed fields, removed fields, node
   structure, validators, or ASDF tags?
2. **Metadata optionality (RAD/RDM)** — Marking metadata required/optional,
   adding defaults, or filling keys “because the step wants them”?
   - Do **not** invent or require metadata that RAD/RDM treat as optional
     solely to make a romancal step convenient.
   - Do **not** set optional RAD/RDM metadata to placeholder/sentinel values
     in pipeline outputs unless product definitions and docs say so.
   - If a step needs a value that is optional upstream, gate on presence,
     document the contract, or propose a **RDM/RAD** schema change—do not
     silently harden optionality inside romancal only.
3. **Array / dtype contracts (STCAL)** — Changing dtype, shape, unit, stride,
   masked vs plain array, or in-place mutation of arrays passed into `stcal`?
   - Treat dtypes and array kinds expected by `stcal` APIs as a **cross-repo
     contract**. Do not cast, view, or replace arrays in a way that violates
     what STCAL documents or tests, without a paired STCAL change.
   - If STCAL must accept a new type/shape, plan a **stcal** PR (and pins for
     testing) rather than only patching romancal call sites.
4. **Algorithm ownership** — Logic that is generic calibration math vs
   Roman-only wiring/products?
5. **Simulation fixtures** — Truth/sim inputs that come from `romanisim`?

**Heuristic home table:**

| Smell | Likely home |
|---|---|
| ASDF/schema, required vs optional metadata, model fields | **RAD** and/or **RDM** |
| Datamodel Python API, Roman-specific model classes | **RDM** (may need RAD schema first) |
| Shared calibration algorithms, array-level numeric APIs | **STCAL** |
| Step/pipeline wiring, Roman products, associations | **romancal** |
| Step infrastructure, step configs as framework | `stpipe` |
| Simulation inputs used by tests | `romanisim` |

**Handoff requirement:** If the check flags RAD/RDM/STCAL/stpipe/romanisim,
list which check fired and the proposed repo split in the work report. Do not
silently implement only the romancal half.

If dual-repo work is approved (`CONTRIBUTING.md`):

1. Editable installs of both packages in one environment.
2. Separate PRs; cross-link them in descriptions.
3. Temporary `pyproject.toml` git pin **only** to prove tests, e.g.
   `"stcal @ git+https://github.com/<user>/stcal.git@<branch>"`
4. **Revert pins before merge.** Leaving pins is a release defect.

Do not automatically clone or modify sibling repos unless the human asks.

## Code and test conventions (non-obvious)

- Match surrounding code; pre-commit/ruff are the style authority.
- Prefer real datamodels, in-repo fixtures, and existing helpers over heavy mocks.
- New tests should state their **purpose** (short docstring).
- Do not delete or weaken failing tests to get green.
- No drive-by refactors, dependency bumps, or unrelated reformat.
- Extend existing `stpipe` / step / pipeline patterns; do not introduce parallel frameworks.

## AI policy (mandatory)

From `AI_POLICY.md` and STScI policy:

1. **Prohibited tools** (including DeepSeek and any others listed by STScI) must not be used or suggested.
2. **No autonomous agents** submitting issues, PRs, or review comments.
3. The human must understand and be able to defend every change.
4. PRs must disclose AI assistance (which tools, how used).
5. Do not ghost-write maintainer/reviewer engagement as a substitute for the human.
6. Licensing: no incompatible paste-ins; contributor owns license compliance.
7. Presence of AI assistance does not lower the bar for tests, docs, or style.

## Boundaries

### Always

- Keep the diff scoped to the requested task.
- Run targeted unit tests for touched code before handoff.
- Run pre-commit before handoff when code changed.
- Preserve PR-template and AI-disclosure expectations in any draft PR text.
- Prefer existing test helpers/fixtures.

### Ask first

- `pyproject.toml` dependency pins, git URLs, or version bounds
- Edits that may belong in **RAD** / **RDM** / **STCAL** / stpipe / romanisim
- Making optional RAD/RDM metadata required, or writing optional metadata by default
- Changing dtypes/shapes of arrays passed into STCAL
- `--bigdata`, `--slow`, regtests, truth okify
- CRDS context or reference-file assumptions
- New dependencies; CI / workflow changes
- Any `git rebase` / history rewrite / force-push
- Breaking API or product behavior

### Never

- `git push` (or any remote update) unless the human **explicitly** asks
- Push to `main`, open PRs from `main` as the head branch, or force-push shared branches
- Rewrite git rebase tooling or other contributors’ branches
- Commit secrets, tokens, private keys, CRDS credentials, or huge data caches
- Open/merge PRs or post issue/PR comments as a bot
- Use prohibited AI tools
- Okify regtest truths without explicit approval
- Remove or gut failing tests to silence CI
- Leave temporary dependency git pins in merge-ready code
- Reformat or “clean up” unrelated files
- Silently harden optional RAD/RDM metadata or break STCAL array contracts in romancal-only diffs

## How to report work

When finishing a task, tell the human:

1. What changed (concepts + paths), not a full code dump
2. Commands run and outcomes (pass/fail; which heavy suites were **not** run)
3. **Cross-repo impact check** result (none, or which RAD/RDM/STCAL/… items fired)
4. Assumptions, risks, and follow-ups (changelog PR#, dual-repo links, regtest URL)
5. Draft PR title/body sections if asked, including AI disclosure

---

## Maintainer notes (v1 scope)

- **v1:** this single always-on file only. Specialist role files
  (e.g. `.github/agents/*.agent.md`) come later if usage justifies them (post–Phase 0).
- Prefer short, human-curated, non-inferable rules. Link human docs instead of
  restating them. Remove any rule that would not change agent behavior if deleted.
- When editing this file, keep signal high: concrete commands, boundaries, and
  cross-repo stop-points beat long narrative restatements of `CONTRIBUTING.md`.
