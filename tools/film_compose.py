# Lays the caption PNGs over the film, each between its start and end.
# Usage: python3 compose.py film.mp4 captions.tsv capsdir out.mp4
import subprocess, sys
film, tsv, caps, out = sys.argv[1:5]
rows = [l.split('\t', 2) for l in open(tsv, encoding='utf-8').read().splitlines() if l.strip()]
cmd = ['ffmpeg', '-y', '-loglevel', 'error', '-i', film]
for k in range(len(rows)):
    cmd += ['-i', f'{caps}/caption_{k:03d}.png']
chain, last = [], '0:v'
for k, (start, end, text) in enumerate(rows):
    title = text.startswith('#')
    y = '(main_h-overlay_h)/2' if title else 'main_h-overlay_h-22'
    label = f'v{k}'
    chain.append(f"[{last}][{k + 1}:v]overlay=x=(main_w-overlay_w)/2:y={y}:enable='between(t,{start},{float(end) - 0.001})'[{label}]")
    last = label
cmd += ['-filter_complex', ';'.join(chain), '-map', f'[{last}]', '-c:v', 'libx264', '-preset', 'slow', '-crf', '19',
        '-pix_fmt', 'yuv420p', '-movflags', '+faststart', out]
subprocess.run(cmd, check=True)
