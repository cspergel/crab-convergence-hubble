#!/bin/bash
# Rebuild the path-filtered history of the Crab note's files (branch provenance-history) from the original, private
# repository. Only someone with access to that repository can run it. For each original commit that touched the
# paths below, it writes a commit holding only those paths, with the original blobs (byte-identical, so the same blob
# hashes), the original author, committer, dates and message (Claude-Session lines dropped) and a
# "Private-repo-commit: <hash>" trailer. The output is deterministic: run on the same original commits it gives the
# same commit hashes as the published branch.
#
# Usage: tools/provenance/rebuild_history.sh <original repo> <target repo> [tip commit, default 960195b] [branch]
set -euo pipefail
SRC="$1"; DST="$2"; TIP="${3:-960195b}"; BRANCH="${4:-provenance-history}"
PATHS=(docs/research/2026-12-01-crab-blind-age-protocol.md docs/research/2026-12-01-crab-extended-analysis.md
  docs/research/2026-12-02-crab-round2.md docs/research/2026-12-01-crab-prior-art.md docs/paper/short-form-rnaas.md
  docs/paper/rnaas/crab_note.tex docs/paper/rnaas/crab_note_figure.pdf)
for f in crab_blind_age crab_blind_age_seal crab_blind_age_pulsar crab_blind_age_figure crab_blind_age_blocks \
         crab_epoch_reimaging crab_resampling_control crab_note_figure crab_extended crab_round2_figure crab_round2_fit \
         crab_round2_knots crab_round2_null crab_vs_literature; do
  PATHS+=("tools/paper/$f.py")
done
for f in crab_blind_age.json crab_blind_age.png crab_blind_age_blocks.json crab_blind_age_followup_a_blinded.json \
         crab_blind_age_followup_a_images.json crab_blind_age_followup_a_unblinded.json crab_blind_age_results_blinded.json \
         crab_blind_age_results_unblinded.json crab_epoch_reimaging.json crab_epoch_reimaging.png crab_extended_accel.json \
         crab_extended_distance.json crab_extended_global.json crab_extended_plates.json crab_extended_pulsar.json \
         crab_note_figure.json crab_note_figure.pdf crab_note_figure.png crab_resampling_control.json crab_round2.json \
         crab_round2.png crab_round2_fit.json crab_round2_null_split.json crab_vs_literature.json crab_vs_literature.png; do
  PATHS+=("docs/research/figures/$f")
done

IDX="$(git -C "$DST" rev-parse --absolute-git-dir)/history-index.tmp"
MSG="$(git -C "$DST" rev-parse --absolute-git-dir)/history-msg.tmp"
parent=""
for c in $(git -C "$SRC" log --reverse --format=%H "$TIP" -- "${PATHS[@]}"); do
  listing=$(git -C "$SRC" ls-tree -r "$c" -- "${PATHS[@]}")
  while read -r mode type sha path; do
    if ! git -C "$DST" cat-file -e "$sha" 2>/dev/null; then
      new=$(git -C "$SRC" cat-file blob "$sha" | git -C "$DST" hash-object -w --stdin)
      [ "$new" = "$sha" ] || { echo "blob hash mismatch for $path" >&2; exit 1; }
    fi
  done <<< "$listing"
  rm -f "$IDX"
  GIT_INDEX_FILE="$IDX" git -C "$DST" read-tree --empty
  printf '%s\n' "$listing" | GIT_INDEX_FILE="$IDX" git -C "$DST" update-index --index-info
  tree=$(GIT_INDEX_FILE="$IDX" git -C "$DST" write-tree)
  git -C "$SRC" show -s --format=%B "$c" | grep -v '^Claude-Session:' > "$MSG"
  printf 'Private-repo-commit: %s\n' "$c" >> "$MSG"
  export GIT_AUTHOR_NAME="$(git -C "$SRC" show -s --format=%an "$c")"
  export GIT_AUTHOR_EMAIL="$(git -C "$SRC" show -s --format=%ae "$c")"
  export GIT_AUTHOR_DATE="$(git -C "$SRC" show -s --format=%aI "$c")"
  export GIT_COMMITTER_NAME="$(git -C "$SRC" show -s --format=%cn "$c")"
  export GIT_COMMITTER_EMAIL="$(git -C "$SRC" show -s --format=%ce "$c")"
  export GIT_COMMITTER_DATE="$(git -C "$SRC" show -s --format=%cI "$c")"
  if [ -z "$parent" ]; then
    new=$(git -C "$DST" commit-tree "$tree" -F "$MSG")
  else
    new=$(git -C "$DST" commit-tree "$tree" -p "$parent" -F "$MSG")
  fi
  echo "${c:0:7} -> ${new:0:7}"
  parent=$new
done
rm -f "$IDX" "$MSG"
git -C "$DST" update-ref "refs/heads/$BRANCH" "$parent"
