# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the standalone section scanner on an existing mesh. Never mesh or modify a case."""
import json, subprocess,sys
from pathlib import Path

def parameters(name):
    turns={'naca':0,'turn4':4,'turn12':12,'wing':0,'finite':0,'blunt':0,'swept':0}
    if name in turns:
        walls=['upper','lower']
        if name in ('wing','finite','blunt','swept'):walls.append('tip')
        if name=='blunt':walls.append('base')
        return walls,(['--sweep','15'] if name=='swept' else [])+['--frame','xyz','--origin','.5','0','0','--turn',str(turns[name]),'--airfoil','--sections','2000','--rays','500']
    if name=='rotor':
        return ['blade_1','blade_2','blade_3','blade_4','blade_tip'],['--frame','zyx','--sections','600','--rays','1700']
    if name=='prop':
        return ['Propeller'],['--frame','zxy','xyz','yzx','--sections','600','--rays','1700']
    if name=='flat_plate_offset_layers':return ['plate'],['--frame','xyz','--sheet']
    if name in ('shallow_junction_flat_wall','shallow_junction_twisted_wall'):return ['wall'],['--frame','xzy','--sheet']
    if name.startswith('blade_'):return ['blade'],[]
    if name=='shallow_junction_sphere':return ['sphere'],[]
    if name=='propeller_offset_layers':return ['rotor'],[]
    if name.startswith('naca0012') or name.startswith('swept_wing'):return ['upper','lower'],[]
    return ['body'],[]

def run(case,dest,name):
    walls,args=parameters(name)
    out=dest/name
    cmd=[sys.executable,'-B',str(Path(__file__).with_name('solid_continuity.py')),str(case.resolve()),'--out',str(out),'--walls',*walls,*args]
    if (out/'report.json').exists():raise FileExistsError('choose a new destination for '+str(out))
    r=subprocess.run(cmd)
    if r.returncode not in (0,1,2) or not (out/'report.json').is_file():raise RuntimeError('scan failed '+name)
    report=json.loads((out/'report.json').read_text())
    if not (report['totals']['reference_intervals']+report['totals']['expected_one_sided']):raise ValueError('no coverage '+name)
if __name__=='__main__':
    base,dest=map(Path,sys.argv[1:3])
    for name in sys.argv[3:]:
        run(base/name,dest,name)
