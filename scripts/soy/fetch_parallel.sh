#!/usr/bin/env bash
# Fetch open-access full text + supplements, 4 papers at a time, at most 6 minutes per paper.
cd "$(dirname "$0")/../.."
LIST=${1:-data/literature/to_fetch.txt}
F=~/.claude/skills/qtl-literature-mining/scripts/fetch_fulltext.py
grep -v '^$' "$LIST" | while read id; do [ -f data/literature/papers/$id/.supp_done ] || echo $id; done | \
  xargs -P 4 -I{} sh -c "timeout 360 python3.13 $F . {} || echo '{}: TIMEOUT or error'"
echo FETCH DONE
