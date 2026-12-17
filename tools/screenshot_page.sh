#!/bin/sh
# Render docs/index.html to results/page.png with a headless Chrome.
# Optional: the page is a single self-contained file, this is only for the README image.
set -e
here=$(cd "$(dirname "$0")/.." && pwd)
"${CHROME:-google-chrome}" --headless=new --no-sandbox --disable-gpu --hide-scrollbars \
  --window-size=1180,4300 --screenshot="$here/results/page.png" "file://$here/docs/index.html"
echo "wrote $here/results/page.png"
