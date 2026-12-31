# SPDX-License-Identifier: GPL-3.0-or-later
import csv,io
from solid_continuity import scan,np

def box(x,y,z,label):
    xyz=np.array([[i,j,k] for k in z for j in y for i in x],float)
    q=np.array([[0,2,3,1],[4,5,7,6],[0,1,5,4],[2,6,7,3],[0,4,6,2],[1,3,7,5]])
    t=xyz[q[:,[0,1,2,0,2,3]].reshape(-1,3)]
    if label:t=t[:,::-1]
    return t,np.full(len(t),label,dtype=bool)
def compose(*parts):
    t,w=(np.concatenate(seq) for seq in zip(*parts))
    return t,w,np.arange(len(t))
enclosure=box((-2,2),(-2,2),(-2,2),False)
part=lambda x=(-1,1),y=(-1,1): box(x,y,(-1,1),True)
ref=compose(enclosure,part())
def trial(name,mesh):
    r=scan(ref,mesh,'xyz',0,11,40,csv.writer(io.StringIO()))
    print(name,[(k,r[k]) for k in ['reference_intervals','bounded_missing','edge_loss','odd','split','reversed','midpoint_outside']])
    return r
ok=trial('solid',ref)
assert ok['reference_intervals']==440 and ok['sections_with_mismatch']==0
gap=trial('through slot',compose(enclosure,part(x=(-1,-.15)),part(x=(.15,1))))
assert gap['bounded_missing']==66 and gap['missing']==66
assert trial('short end',compose(enclosure,part(x=(-1,.5))))['edge_loss']==110
assert trial('split',compose(enclosure,part(y=(-1,-.1)),part(y=(.1,1))))['split']==440
assert trial('inverted',(ref[0][:,::-1],*ref[1:]))['reversed']==440
q=ref[0][:,:,1].min(1)!=1
assert trial('missing face',tuple(a[q] for a in ref))['odd']==440
assert trial('absent',compose(enclosure))['missing']==440
assert trial('solid displaced',compose(enclosure,part(y=(1.1,1.2))))['displaced']==440
from itertools import permutations
for f in permutations('xyz'):
    assert scan(ref,ref,''.join(f),0,11,40,csv.writer(io.StringIO()))['sections_with_mismatch']==0
print('Six axis permutations verified')
