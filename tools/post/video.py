#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""A video of a recorded view (a snapshot), made on the server, for the Results tab and the assistant.

    start(case, name, fps=30, results=False, every=1, size=None, bashrc=None, mesh_lines=False)   in the background -> status
    status(case, name)                                                          what is made so far
    make(case, name, ...)                                                       the same, waiting for it

The frames go to <case>/pictures/<name>/frame_0001.png, frame_0002.png, ... (emptied first) and the video beside
them: <case>/pictures/<name>.mp4 when ffmpeg is installed, else <case>/pictures/<name>.avi (Motion-JPEG, written
directly), and always <case>/pictures/<name>.gif; the log of the job in <case>/pictures/<name>.log. The frames are
drawn by tools/post/scene_frames.py (VTK off-screen, which needs the X display the server was started with) with the
view's layers, camera and colour range; results=True draws them from every saved result instead of the files
recorded during the run (a run that recorded nothing, or a view set up afterwards).
"""
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PICTURES = 'pictures'
VIDEO_FORMATS = ('mp4', 'avi', 'gif', 'webp')
_JOBS = {}


class VideoError(Exception):
    pass


def _name(name):
    n = re.sub(r'[^A-Za-z0-9_]', '_', str(name or '').strip())[:40]
    if not n or not n[0].isalpha():
        raise VideoError('give the name of a recorded view (letters, digits and _)')
    return n


def paths(case, name):
    folder = Path(case) / PICTURES
    return folder / name, folder / (name + '.log')


def command(case, name, fps=30.0, results=False, every=1, size=None, bashrc=None, mesh_lines=False):
    out, _ = paths(case, name)
    fps = float(fps)
    if not 0 < fps <= 120:
        raise VideoError('frames per second: above 0, at most 120')
    cmd = [sys.executable, str(HERE / 'scene_frames.py'), str(case), name, '--out', str(out), '--clear', '--video',
           '--fps', '%g' % fps, '--formats', 'video,gif', '--every', str(max(1, int(every)))]
    if size:
        if not re.fullmatch(r'\d{2,5}x\d{2,5}', str(size)):
            raise VideoError('size: width x height in pixels, such as 1280x720')
        cmd += ['--size', str(size)]
    if results:
        cmd += ['--from-results'] + (['--bashrc', str(bashrc)] if bashrc else [])
    if mesh_lines:
        cmd += ['--mesh-lines']
    return cmd


def running(case, name):
    p = _JOBS.get((str(Path(case).resolve()), name))
    return p is not None and p.poll() is None


def start(case, name, fps=30.0, results=False, every=1, size=None, bashrc=None, mesh_lines=False):
    """Start making the video in the background; -> status."""
    name = _name(name)
    case = Path(case).resolve()
    if running(case, name):
        raise VideoError('the video of %s is being made already' % name)
    cmd = command(case, name, fps, results, every, size, bashrc, mesh_lines)
    out, log = paths(case, name)
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, 'w') as f:
        f.write('# %s: %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), ' '.join(cmd[1:])))
    p = subprocess.Popen(cmd, stdout=open(log, 'a'), stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                         cwd=str(HERE), start_new_session=True)
    _JOBS[(str(case), name)] = p
    return status(case, name)


def status(case, name):
    """{'name', 'running', 'frames', 'folder', 'videos': {format: path}, 'log': last lines, 'failed'}"""
    name = _name(name)
    case = Path(case).resolve()
    out, log = paths(case, name)
    frames = sorted(f.name for f in out.iterdir() if re.match(r'^frame_\d+\.(png|jpg)$', f.name)) if out.is_dir() else []
    videos = {}
    for ext in VIDEO_FORMATS:
        f = out.parent / ('%s.%s' % (name, ext))
        if f.exists():
            videos[ext] = str(f)
    text = log.read_text(errors='replace') if log.exists() else ''
    lines = [x for x in text.splitlines() if x.strip()]
    run = running(case, name)
    p = _JOBS.get((str(case), name))
    failed = (not run and p is not None and p.returncode not in (0, None)) or any(x.startswith('scene_frames:') for x in lines)
    return {'name': name, 'running': run, 'frames': len(frames), 'folder': str(out), 'videos': videos,
            'log': lines[-12:], 'failed': bool(failed)}


def make(case, name, fps=30.0, results=False, every=1, size=None, bashrc=None, mesh_lines=False, timeout=3600):
    """Make the video and wait for it; -> status."""
    name = _name(name)
    case = Path(case).resolve()
    cmd = command(case, name, fps, results, every, size, bashrc, mesh_lines)
    out, log = paths(case, name)
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, 'w') as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, cwd=str(HERE), timeout=timeout)
    st = status(case, name)
    st['failed'] = st['failed'] or r.returncode != 0
    return st
