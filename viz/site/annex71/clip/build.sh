#!/usr/bin/env bash
# Build the floor-day clip: page from scene.js (skill template), data inlined from the git-ignored JSON, rendered in both
# themes and encoded for the site exactly as the earlier guide clips. This file holds no data.
#   bash build.sh DATA_JSON OUT_DIR [stills TIMES]
# OUT_DIR receives page.html (it holds the measured inputs: keep it out of git), the clips, the posters and work/.
# Encode: 1280x720, 30 fps, H.264 yuv420p, BT.709 tv range in the SPS (VUI), no colr box, no x264 SEI, no metadata,
# no audio; posters = the final frame drawn by the page, RGB PNG, stripped with exiftool.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
DATA=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
OUT=$2 MODE=${3:-clip} TIMES=${4:-}
NAME=floor-day
S=${MX_RENDERER:?set MX_RENDERER to the directory of the motion-clip renderer (not included in this repository)}
mkdir -p "$OUT/work"
cd "$OUT"

# Another agent may be rendering: start only with at least 45 % of memory free.
free=$(memory_pressure | awk -F': ' '/free percentage/ {gsub("%", "", $2); print $2}')
[ "${free:-0}" -ge 45 ] || { echo "memory free ${free}% < 45%: not rendering" >&2; exit 4; }

# 1. page: template + scene, then the data inlined between the MX-DATA markers (read back and compared)
rm -f page.html
node "$S/scripts/page.mjs" "$HERE/scene.js" page.html
printf '// Silent clip: no narration timings. The scene sets its beats in seconds (window.MX_TIMINGS in scene.js).\n' > timings.js
node --input-type=module - "$DATA" page.html <<'JS'
import fs from 'node:fs';
import crypto from 'node:crypto';
const [data, page] = process.argv.slice(2);
const raw = fs.readFileSync(data, 'utf8');
const obj = JSON.parse(raw);
const json = JSON.stringify(obj).replace(/</g, '\\u003c');
const block = `<script data-mx-data="floor">(window.MX_DATA = window.MX_DATA || {})["floor"] = ${json};</script>`;
let html = fs.readFileSync(page, 'utf8');
const B = '<!-- MX-DATA:BEGIN', E = '<!-- MX-DATA:END -->';
const b = html.indexOf(B), e = html.indexOf(E), bEnd = html.indexOf('-->', b) + 3;
if (b < 0 || e < b) throw new Error('MX-DATA markers not found');
html = html.slice(0, bEnd) + '\n' + block + '\n' + html.slice(e);
fs.writeFileSync(page, html);
const back = fs.readFileSync(page, 'utf8');
const m = /<script data-mx-data="floor">\(window\.MX_DATA = window\.MX_DATA \|\| \{\}\)\["floor"\] = ([\s\S]*?);<\/script>/.exec(back);
const h = s => crypto.createHash('sha256').update(s).digest('hex');
if (!m || h(JSON.stringify(JSON.parse(m[1]))) !== h(JSON.stringify(obj))) throw new Error('inlined data differs from ' + data);
console.error(`[inline] floor: ${raw.length} bytes from ${data}, read back equal (sha256 of the JSON file ${h(raw).slice(0, 12)})`);
JS

if [ "$MODE" = stills ]; then
  for theme in light dark; do
    rm -rf "work/stills-$theme"
    node "$S/scripts/render.mjs" page.html --style "hanji-$theme" --stills "$TIMES" --out "work/stills-$theme" --sheet --strict
  done
  exit 0
fi

for theme in light dark; do
  style=hanji-$theme; suffix=$([ "$theme" = dark ] && echo -dark || true)
  # 2. frames at 1920x1080 through the skill's renderer (layout check strict), near-lossless intermediate
  node "$S/scripts/render.mjs" page.html --style "$style" --out "work/raw-$theme.mp4" --crf 4 --strict --quiet
  # 3. site encode, scaled to 1280x720 in YUV (BT.709 in and out); setparams tags primaries and transfer
  ffmpeg -hide_banner -loglevel error -y -i "work/raw-$theme.mp4" \
    -vf "scale=1280:720:flags=lanczos:in_color_matrix=bt709:out_color_matrix=bt709:in_range=tv:out_range=tv,setparams=color_primaries=bt709:color_trc=bt709:colorspace=bt709:range=tv" \
    -c:v libx264 -preset slow -crf 18 -pix_fmt yuv420p -r 30 \
    -colorspace bt709 -color_primaries bt709 -color_trc bt709 -color_range tv \
    -map_metadata -1 -map_chapters -1 -fflags +bitexact -flags:v +bitexact -metadata:s:v encoder= \
    -bsf:v filter_units=remove_types=6 -movflags +faststart -an "work/enc-$theme.mp4"
  #    the tags stay in the SPS; a stream copy with the container fields unset drops the colr box the site scan refuses
  ffmpeg -hide_banner -loglevel error -y -i "work/enc-$theme.mp4" -map 0:v:0 -c copy \
    -color_primaries unknown -color_trc unknown -colorspace unknown -color_range unknown \
    -map_metadata -1 -map_chapters -1 -fflags +bitexact -movflags +faststart -an "$NAME$suffix.mp4"
  # 4. poster: the final frame drawn by the page, scaled to 1280x720
  rm -rf "work/end-$theme"
  dur=$(jq -r '.dur' "work/raw-$theme.json")
  last=$(python3 -I -c "import sys; print(float(sys.argv[1]) - 1/30)" "$dur")
  node "$S/scripts/render.mjs" page.html --style "$style" --stills "$last" --out "work/end-$theme" --strict --quiet
  ffmpeg -hide_banner -loglevel error -y -i "work/end-$theme"/still-000-*.png -vf "scale=1280:720:flags=lanczos" -pix_fmt rgb24 \
    -frames:v 1 -update 1 -map_metadata -1 -fflags +bitexact "$NAME$suffix.png"
  exiftool -q -all= -overwrite_original "$NAME$suffix.png"
done
ls -l "$NAME.mp4" "$NAME-dark.mp4" "$NAME.png" "$NAME-dark.png"
