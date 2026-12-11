#!/usr/bin/env bash
# Site encode of the Blender frames, following the encode steps of clips/build.sh (canvas clips):
# 1280x720, 30 fps, H.264 yuv420p, BT.709 tv range tagged in the stream (setparams, SPS VUI), no container colr box,
# no audio, no metadata, no x264 info SEI; poster = the final frame.
#   bash encode.sh FRAMES_DIR NAME          (writes NAME.mp4 and NAME.png in the current directory)
# Only difference from build.sh: the input is the renderer's RGB PNG frames (1920x1080) instead of a near-lossless
# YUV mp4, so the scale converts RGB to BT.709 tv-range YUV (out_color_matrix/out_range) as it downsizes.
set -euo pipefail
IN=$1 NAME=$2
mkdir -p work
ffmpeg -hide_banner -loglevel error -y -framerate 30 -i "$IN/f%04d.png" \
  -vf "scale=1280:720:flags=lanczos:out_color_matrix=bt709:out_range=tv,format=yuv420p,setparams=color_primaries=bt709:color_trc=bt709:colorspace=bt709:range=tv" \
  -c:v libx264 -preset slow -crf 18 -pix_fmt yuv420p -r 30 \
  -colorspace bt709 -color_primaries bt709 -color_trc bt709 -color_range tv \
  -map_metadata -1 -map_chapters -1 -fflags +bitexact -flags:v +bitexact -metadata:s:v encoder= \
  -bsf:v filter_units=remove_types=6 -movflags +faststart -an "work/enc-$NAME.mp4"
ffmpeg -hide_banner -loglevel error -y -i "work/enc-$NAME.mp4" -map 0:v:0 -c copy \
  -color_primaries unknown -color_trc unknown -colorspace unknown -color_range unknown \
  -map_metadata -1 -map_chapters -1 -fflags +bitexact -movflags +faststart -an "$NAME.mp4"
last=$(ls "$IN"/f*.png | sort | tail -n 1)
# The renderer tags its PNGs (sRGB, cICP, ICC); clear the colour tags so the poster carries no cHRM/gAMA/sRGB chunk,
# like the canvas posters (exiftool -all= does not remove those chunks).
ffmpeg -hide_banner -loglevel error -y -i "$last" -vf "scale=1280:720:flags=lanczos,setparams=color_primaries=unknown:color_trc=unknown:colorspace=unknown" -pix_fmt rgb24 \
  -frames:v 1 -update 1 -map_metadata -1 -fflags +bitexact "$NAME.png"
exiftool -q -all= -overwrite_original "$NAME.png"
ls -l "$NAME.mp4" "$NAME.png"
