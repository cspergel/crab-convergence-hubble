# Provenance: when the protocol, the frozen code and the results were committed

The analysis was developed in the author's own git repository, which also holds unrelated, unpublished work and is
**private**. This public repository was assembled from it on 2 December 2026. The commit hashes and timestamps below
are copied from the private repository for the record. On their own they cannot be checked by a reader: the private
commits cannot be fetched, and git timestamps are written by the committer's own machine. The sections after the
table say what can be checked, and how.

## The timeline (private repository, all on 1 December 2026, US Eastern time, UTC−5)

| Step | Commit | Author / commit time | Paper files changed |
|---|---|---|---|
| Exploratory model re-imaging (not blind), same HST files | `4ad6277bd88d74b382057bf799ba306e99087edc` | 07:58:36 | `tools/paper/crab_epoch_reimaging.py`, its JSON and PNG |
| **Protocol** committed, before any measurement in it | `dbf90ce7fb7a0edf78d9ae4b9abf55987aa14d04` | 08:25:21 | protocol (261 lines) |
| Prior-art notes | `57d9714` | 08:31:12 | `docs/research/2026-12-01-crab-prior-art.md` |
| **Amendment 1**, before the freeze and before unblinding | `cb69c7f6ff878555363965baa23808b7628c30ce` | 08:31:36 | protocol (+48 lines) |
| **Frozen code**, before unblinding | `db8094a5f7608f6180e8606479d77c2619bc74c8` | 08:39:55 | `crab_blind_age.py`, `crab_blind_age_figure.py`, `crab_blind_age_seal.py` |
| Deviations found while blinded; frozen state recorded | `ebaf8b57d6db42b1f6eb27bf7eff6fa123752815` | 08:40:09 | protocol |
| **Unblinded results** (run once with `CRAB_UNBLIND=1`) | `91a4d423309b349165468c60c042319e08bd631a` | 08:46:21 | protocol results section, blinded and unblinded JSON, plate |
| **Follow-up A protocol** (designed after unblinding) | `37f03c7328b353e9a5c9fb908f6f8745431aaef2` | 08:52:02 | protocol (+64 lines) |
| **Follow-up A frozen code** | `bdd2fa30cc5433dd102b4bafb36f120265d6fb9c` | 09:24:03 | `crab_blind_age_pulsar.py` (new), `crab_blind_age.py` (opt-in `SCALE_FROM_DET`), `crab_blind_age_seal.py` (`--followup-a`) |
| Follow-up A data and deviations, frozen state recorded | `7c3b0cf6a65da1239a6e33a96f25fde6bf6677d1` | 09:24:26 | protocol |
| **Follow-up A unblinded results** | `c76bcd59d9592898e3fa08faee2fc770e4d3b7c0` | 09:29:44 | protocol, Follow-up A JSON (blinded, unblinded, images), plate |

Author and committer times are identical for every commit above. Each of these commits changed only the paper files
listed (no other files in the private repository), as the `--stat` summaries below show.

### Third-party timestamps: pushes to GitHub

The private repository's `orion-volume` branch is hosted on GitHub. GitHub records when each push arrives; these
records are visible to the repository's owner (the GitHub events API, which keeps about 90 days), not to the public.
Read on 2 December 2026:

| GitHub received the push at (UTC) | Eastern | Branch head after the push | Commits from the table that it first contained |
|---|---|---|---|
| 2026-12-01 13:40:30 | 08:40:30 | `db8094a` | `4ad6277`, `dbf90ce`, `cb69c7f`, `db8094a` |
| 2026-12-01 14:01:11 | 09:01:11 | `52a019c` | `ebaf8b5`, `91a4d42`, `37f03c7` |
| 2026-12-01 14:40:54 | 09:40:54 | `1b4747e` | `bdd2fa3`, `7c3b0cf`, `c76bcd5` |

What this shows: the protocol, its amendment and the frozen code of the main analysis were on GitHub at 13:40:30 UTC,
before the unblinded-results commit was written (13:46:21 UTC by its own timestamp) and before it reached GitHub
(14:01:11 UTC). What it does not show: when the unblinded run itself was executed (only the local commit times and the
protocol's own record speak to that), or a separation on GitHub between Follow-up A's frozen code and its results,
which arrived in the same push. The Follow-up A protocol (`37f03c7`) reached GitHub at 14:01:11 UTC, before its code
was frozen.

## `git show --stat`, restricted to the paper files

Output of `git show --stat --format=... <commit> -- <paper paths>` in the private repository. For every commit here
the restricted summary is identical to the unrestricted one.

```
commit 4ad6277bd88d74b382057bf799ba306e99087edc
AuthorDate: 2026-12-01T07:58:36-05:00
CommitDate: 2026-12-01T07:58:36-05:00
    Paper figure: the Crab re-imaged at Hubble's 2000 epoch from our 2022 model (tools/paper/crab_epoch_reimaging.py)
 docs/research/figures/crab_epoch_reimaging.json | 803 +++++
 docs/research/figures/crab_epoch_reimaging.png  | Bin 0 -> 2557675 bytes
 tools/paper/crab_epoch_reimaging.py             | 733 +++++
 3 files changed, 1536 insertions(+)

commit dbf90ce7fb7a0edf78d9ae4b9abf55987aa14d04
AuthorDate: 2026-12-01T08:25:21-05:00
CommitDate: 2026-12-01T08:25:21-05:00
    Crab blind age protocol: pre-registered before any measurement
 docs/research/2026-12-01-crab-blind-age-protocol.md | 261 +++++
 1 file changed, 261 insertions(+)

commit cb69c7f6ff878555363965baa23808b7628c30ce
AuthorDate: 2026-12-01T08:31:36-05:00
CommitDate: 2026-12-01T08:31:36-05:00
    Crab blind age protocol: amendment 1, before the freeze and before any unblinding
 docs/research/2026-12-01-crab-blind-age-protocol.md | 48 +++++
 1 file changed, 48 insertions(+)

commit db8094a5f7608f6180e8606479d77c2619bc74c8
AuthorDate: 2026-12-01T08:39:55-05:00
CommitDate: 2026-12-01T08:39:55-05:00
    Crab blind age analysis: frozen code (before unblinding)
 tools/paper/crab_blind_age.py        | 769 +++++
 tools/paper/crab_blind_age_figure.py | 126 +++++
 tools/paper/crab_blind_age_seal.py   |  26 +++
 3 files changed, 921 insertions(+)

commit ebaf8b57d6db42b1f6eb27bf7eff6fa123752815
AuthorDate: 2026-12-01T08:40:09-05:00
CommitDate: 2026-12-01T08:40:09-05:00
    Crab blind age protocol: deviations found while blinded, and the frozen state (db8094a)
 docs/research/2026-12-01-crab-blind-age-protocol.md | 30 +++++-
 1 file changed, 29 insertions(+), 1 deletion(-)

commit 91a4d423309b349165468c60c042319e08bd631a
AuthorDate: 2026-12-01T08:46:21-05:00
CommitDate: 2026-12-01T08:46:21-05:00
    Crab blind age: unblinded results and the paper plate
 docs/research/2026-12-01-crab-blind-age-protocol.md         | 137 +++-
 docs/research/figures/crab_blind_age.json                   | 823 +++++
 docs/research/figures/crab_blind_age.png                    | Bin 0 -> 1351368 bytes
 docs/research/figures/crab_blind_age_results_blinded.json   | 806 +++++
 docs/research/figures/crab_blind_age_results_unblinded.json | 806 +++++
 tools/paper/crab_blind_age_figure.py                        |  51 +-
 6 files changed, 2604 insertions(+), 19 deletions(-)

commit 37f03c7328b353e9a5c9fb908f6f8745431aaef2
AuthorDate: 2026-12-01T08:52:02-05:00
CommitDate: 2026-12-01T08:52:02-05:00
    Crab blind age protocol: Follow-up A pre-registered (designed after unblinding)
 docs/research/2026-12-01-crab-blind-age-protocol.md | 64 +++++
 1 file changed, 64 insertions(+)

commit bdd2fa30cc5433dd102b4bafb36f120265d6fb9c
AuthorDate: 2026-12-01T09:24:03-05:00
CommitDate: 2026-12-01T09:24:03-05:00
    Crab blind age Follow-up A: frozen code (before unblinding)
 tools/paper/crab_blind_age.py        |  13 +-
 tools/paper/crab_blind_age_pulsar.py | 234 +++++
 tools/paper/crab_blind_age_seal.py   |  11 +-
 3 files changed, 254 insertions(+), 4 deletions(-)

commit 7c3b0cf6a65da1239a6e33a96f25fde6bf6677d1
AuthorDate: 2026-12-01T09:24:26-05:00
CommitDate: 2026-12-01T09:24:26-05:00
    Crab blind age Follow-up A: data, deviations found while blinded, frozen state (bdd2fa3)
 docs/research/2026-12-01-crab-blind-age-protocol.md | 42 +++++
 1 file changed, 42 insertions(+)

commit c76bcd59d9592898e3fa08faee2fc770e4d3b7c0
AuthorDate: 2026-12-01T09:29:44-05:00
CommitDate: 2026-12-01T09:29:44-05:00
    Crab blind age Follow-up A: unblinded results; the pulsar trace-back passes
 docs/research/2026-12-01-crab-blind-age-protocol.md            |   45 +
 docs/research/figures/crab_blind_age.json                      |  238 +++
 docs/research/figures/crab_blind_age.png                       |  Bin 1351368 -> 1398032 bytes
 docs/research/figures/crab_blind_age_followup_a_blinded.json   |  227 ++
 docs/research/figures/crab_blind_age_followup_a_images.json    | 5590 +++++
 docs/research/figures/crab_blind_age_followup_a_unblinded.json |  238 +++
 tools/paper/crab_blind_age_figure.py                           |   29 +-
 7 files changed, 6361 insertions(+), 6 deletions(-)
```

(The `+` bars are shortened here; the counts are as git printed them.)

## The path-filtered history (`provenance-history` branch)

A rewritten history cannot keep the original commit hashes: a git commit hash covers the whole tree of the repository
and every parent, so dropping the unrelated files changes every hash. What a filtered history can keep is everything
else, and that is what the `provenance-history` branch does (built by `tools/provenance/rebuild_history.sh`, plain git
plumbing, no third-party tool):

- one commit for each of the 20 original commits that touched the note's files (the 11 above, then the extended
  analysis, Round 2 and the note's drafts up to `960195b`, 2 December 2026), in the original order;
- each commit holds only the note's files (the paths listed in the script; nothing else from the private repository
  is in any commit), with **byte-identical file contents**, so every file keeps its original git blob hash;
- the original author, committer, dates and commit message, with a `Private-repo-commit: <full hash>` trailer naming
  the original commit (lines linking to private AI-assistant sessions were removed from the messages);
- deterministic: running the script on the private repository again produces exactly the same commit hashes.

| Original (private) | `provenance-history` |
|---|---|
| `4ad6277` exploratory re-imaging | `c157e81` |
| `dbf90ce` protocol | `0dfd9c3` |
| `57d9714` prior art | `f4c619d` |
| `cb69c7f` amendment 1 | `e7b48a4` |
| `db8094a` frozen code | `494812e` |
| `ebaf8b5` deviations, frozen state | `cb84c22` |
| `91a4d42` unblinded results | `6f64039` |
| `37f03c7` Follow-up A protocol | `f5b9484` |
| `bdd2fa3` Follow-up A frozen code | `121eeed` |
| `7c3b0cf` Follow-up A data, deviations | `44735fa` |
| `c76bcd5` Follow-up A results | `aa44c20` |
| `5417a5f` Round 2 (not blind) | `4349c38` |
| `9078965` extended analysis (not blind) | `c23c9ae` |
| `832c12f` note exported for review | `d951ded` |
| `a3f4738` first outside review applied | `5fd4099` |
| `a01f81d` combined figure | `4522b31` |
| `46cbc7a` second outside review applied | `0a22333` |
| `d650ee1` figure orientation fixed | `0858620` |
| `bde436e` third outside review; RNAAS packet | `eb2a79c` |
| `960195b` final text | `969e78c` |

**What a reader can verify from it.** The order of the steps and the content of each file at each step: for example
that the protocol at `0dfd9c3` already fixes the analysis choices that the frozen code at `494812e` implements, and
that the results first appear at `6f64039`. **What they cannot verify from it alone.** That these commits were made
at the times shown, or that the private originals are as stated; git dates are self-reported. Those claims rest on the
private repository, on GitHub's push records above, and on the author. The private repository can be shown to an
editor or referee on request, and running `rebuild_history.sh` against it reproduces this branch's hashes exactly.

The `main` branch is a clean snapshot of the same files with the small changes listed in `README.md` ("Changes from
the code and documents as originally run"); the files in `provenance-history` are the originals, unchanged.
