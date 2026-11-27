#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Numbered frames (frame_0001.png, frame_0002.jpg, ...) stitched into a video, without a browser.

    tools/post/stitch.py <frames folder> [--fps N] [--out FILE] [--formats gif,webp,apng,mp4] [--width W]

Written next to the frames (or as --out says, its extension replaced per format):
  - an animated GIF, always (the Python imaging library, which is installed with the project's tools). A GIF keeps
    each frame for a whole number of hundredths of a second: 1/fps is rounded to that, and the frame time actually
    used is printed;
  - an animated WebP, when the imaging library here can write one (checked at run time), and an animated PNG on
    request (--formats ...,apng: large files, but lossless);
  - an MP4 (H.264, yuv420p, even width and height, for any player and for slides), when the program ffmpeg is on the
    PATH. Without ffmpeg one plain line says so; nothing is installed and the rest is still written (exit 0).
The frames stay as they are, so they can also be stitched by any other tool (see the guide, "Movies").
"""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

FRAME = re.compile(r'^frame_(\d+)\.(png|jpg|jpeg)$', re.I)
NO_FFMPEG = 'MP4 needs the program ffmpeg, which is not on the PATH: %s written, and the frames stay in %s.'


class StitchError(Exception):
    pass


def frames_of(folder):
    """The numbered frames of a folder, in order: [(number, path)]. Mixed extensions: the first one found wins."""
    found = []
    for f in Path(folder).iterdir():
        m = FRAME.match(f.name)
        if m and f.is_file():
            found.append((int(m.group(1)), m.group(2).lower(), f))
    if not found:
        raise StitchError('no frames (frame_0001.png or .jpg ...) in %s' % folder)
    found.sort()
    ext = found[0][1]
    return [(n, f) for n, e, f in found if e == ext]


def webp_animation():
    try:
        from PIL import features
        return bool(features.check('webp')) and bool(features.check_feature('webp_anim'))
    except Exception:
        return False


def _images(frames, width=None):
    """The frames as RGB images of one size (the first frame's, or scaled to the given width)."""
    from PIL import Image
    size = None
    for _, f in frames:
        im = Image.open(f).convert('RGB')
        if size is None:
            w, h = im.size
            if width and width < w:
                size = (int(width), max(1, int(round(h * width / w))))
            else:
                size = (w, h)
        if im.size != size:
            im = im.resize(size, Image.LANCZOS)
        yield im


def ffmpeg_command(ffmpeg, frames, fps, out):
    """The ffmpeg call for an MP4 of the frames: H.264, yuv420p (what every player takes), the width and height padded
    to even numbers (which yuv420p needs), the index at the front of the file (plays while it loads)."""
    first, last = frames[0][0], frames[-1][0]
    ext = frames[0][1].suffix
    folder = frames[0][1].parent
    contiguous = last - first + 1 == len(frames)
    pattern = ['-start_number', str(first), '-i', str(folder / ('frame_%04d' + ext))] if contiguous \
        else ['-pattern_type', 'glob', '-i', str(folder / ('frame_*' + ext))]
    return [ffmpeg, '-y', '-loglevel', 'error', '-framerate', '%g' % fps] + pattern + [
        '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', '-movflags', '+faststart', str(out)]


def stitch(folder, fps=10.0, out=None, formats=('gif', 'webp', 'mp4'), width=None, say=None):
    """Write the animations; -> {'frames', 'fps', 'frameMs', 'written': {format: path}, 'notes': [...]}"""
    say = say or (lambda text: None)
    folder = Path(folder)
    if not folder.is_dir():
        raise StitchError('%s is not a folder' % folder)
    fps = float(fps)
    if not 0 < fps <= 120:
        raise StitchError('frames per second: above 0, at most 120')
    frames = frames_of(folder)
    stem = Path(out).with_suffix('') if out else folder.parent / folder.name
    written, notes = {}, []
    ms = 1000.0 / fps
    gif_ms = max(20, int(round(ms / 10.0)) * 10)            # GIF frame times are whole hundredths of a second
    if 'gif' in formats:
        ims = _images(frames, width)
        first = next(ims)
        # (one palette per frame, chosen from its colours; no dithering: flat colour bands stay flat)
        from PIL import Image
        pal = lambda im: im.quantize(colors=256, method=Image.MEDIANCUT, dither=Image.NONE)  # noqa: E731
        f = stem.with_suffix('.gif')
        pal(first).save(f, save_all=True, append_images=(pal(im) for im in ims), duration=gif_ms, loop=0, optimize=False)
        written['gif'] = str(f)
        if abs(gif_ms - ms) > 0.5:
            notes.append('GIF: %d ms per frame (%.3g frames per second; a GIF counts in hundredths of a second)' % (gif_ms, 1000.0 / gif_ms))
    if 'webp' in formats:
        if webp_animation():
            ims = _images(frames, width)
            f = stem.with_suffix('.webp')
            next_im = next(ims)
            next_im.save(f, save_all=True, append_images=list(ims), duration=int(round(ms)), loop=0, quality=90, method=4)
            written['webp'] = str(f)
        else:
            notes.append('animated WebP: the imaging library here cannot write it')
    if 'apng' in formats:
        ims = _images(frames, width)
        f = stem.with_suffix('.apng.png')
        first = next(ims)
        first.save(f, save_all=True, append_images=list(ims), duration=int(round(ms)), loop=0)
        written['apng'] = str(f)
    if 'mp4' in formats:
        ffmpeg = shutil.which('ffmpeg')
        if ffmpeg:
            f = stem.with_suffix('.mp4')
            cmd = ffmpeg_command(ffmpeg, frames, fps, f)
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode == 0 and f.exists():
                written['mp4'] = str(f)
                notes.append('MP4 written with ffmpeg (%s)' % ffmpeg)
            else:
                notes.append('ffmpeg failed: %s' % ((r.stderr or r.stdout).strip().splitlines() or ['no message'])[-1])
        else:
            made = [{'gif': 'the animated GIF', 'webp': 'the animated WebP', 'apng': 'the animated PNG'}[k] for k in written]
            said = (', '.join(made[:-1]) + ' and ' + made[-1] + ' are') if len(made) > 1 else (made[0] + ' is' if made else 'nothing else is')
            notes.append(NO_FFMPEG % (said, folder))
    for n in notes:
        say(n)
    return {'frames': len(frames), 'fps': fps, 'frameMs': gif_ms if 'gif' in written else ms, 'written': written, 'notes': notes,
            'folder': str(folder)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('folder')
    ap.add_argument('--fps', type=float, default=10.0)
    ap.add_argument('--out', default=None, help='file name (the extension is set per format); default: <folder>.gif etc. beside the folder')
    ap.add_argument('--formats', default='gif,webp,mp4')
    ap.add_argument('--width', type=int, default=None, help='scale the frames down to this width (GIF and WebP)')
    a = ap.parse_args()
    try:
        r = stitch(a.folder, a.fps, a.out, [x.strip() for x in a.formats.split(',') if x.strip()], a.width, say=print)
    except StitchError as e:
        sys.exit('stitch: %s' % e)
    print('%d frames at %g per second' % (r['frames'], r['fps']))
    for k, v in r['written'].items():
        print('  %-5s %s' % (k, v))


if __name__ == '__main__':
    main()
