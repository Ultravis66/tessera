#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Solver-setup test: generate the case files for every physics and boundary combination and
run each for three steps with the real OpenFOAM solver.

    tests/solver/run_matrix.py [name-part ...]

Needs a meshed case: by default the singleOrifice regression run
(work/regression/runs/singleOrifice; run tests/regression/run.py singleOrifice first).
Set SOLVER_TEST_MESH to another meshed case with patches inlet, outlet, orificeRegion and
fixedWalls. Runs are written to work/solver_tests/matrix. OpenFOAM: $OPENFOAM_BASHRC or
/opt/openfoam13/etc/bashrc."""
import os, sys, shutil, subprocess, json, re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
REPO=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(REPO/'tools'/'solver'))
import setup as S
BASHRC=os.environ.get('OPENFOAM_BASHRC','/opt/openfoam13/etc/bashrc')
# the setup writes some files differently for OpenFOAM 13 and 14 (mesh movers): tell it which one runs here
_v=re.search(r'openfoam[-_]?(\d+)',BASHRC,re.I)
os.environ['MESHER_OPENFOAM_VERSION']=_v.group(1) if _v else '13'
SRC=Path(os.environ.get('SOLVER_TEST_MESH', str(REPO/'work'/'regression'/'runs'/'singleOrifice'))); OUT=REPO/'work'/'solver_tests'/'matrix'
base=[('boundaries.inlet.role','velocityInlet'),('boundaries.outlet.role','pressureOutlet'),('run.iterations',3),('run.writeEvery',3),
      ('run.endTime',3e-5),('run.deltaT',1e-5),('run.writeInterval',3e-5),('run.adjustTimeStep',False),('boundaries.inlet.speed',2.0)]
comp=[('physics.flow','compressible')]
tr=[('physics.time','transient')]
V={}
ps0=[('physics.time','pseudo')]
for t in ('laminar','kEpsilon','realizableKE','RNGkEpsilon','kOmega','SpalartAllmaras','kOmegaSST'):
    V['inc_steady_'+t]=[('physics.turbulence',t)]
    V['comp_steady_'+t]=comp+[('physics.turbulence',t)]
for t in ('kOmegaSST','laminar','WALE','Smagorinsky','kEqn','kOmegaSSTDES','SpalartAllmarasDDES'):
    V['inc_trans_'+t]=tr+[('physics.turbulence',t)]
    V['comp_trans_'+t]=comp+tr+[('physics.turbulence',t)]
for pre,extra in (('inc',[]),('comp',comp)):
    V[pre+'_massflow']=extra+[('boundaries.inlet.role','massFlowInlet'),('boundaries.inlet.massFlow',5.0)]
    V[pre+'_totalp']=extra+(ps0 if extra else [])+[('boundaries.inlet.role','totalPressureInlet'),('boundaries.inlet.p0',102000.0 if extra else 50.0)]
    V[pre+'_totalp_dir']=extra+(ps0+[('initial.U',[0,0,5])] if extra else [])+[('boundaries.inlet.role','totalPressureInlet'),('boundaries.inlet.p0',102000.0 if extra else 50.0),('boundaries.inlet.direction','vector'),('boundaries.inlet.vector',[0,0,1])]
    V[pre+'_farfield']=extra+[('boundaries.inlet.role','farField'),('boundaries.outlet.role','farField'),('boundaries.inlet.velocity',[3,0,0]),('boundaries.outlet.velocity',[3,0,0])]
    V[pre+'_walls']=extra+[('boundaries.orificeRegion.motion','moving'),('boundaries.orificeRegion.velocity',[0.1,0,0]),('boundaries.fixedWalls.motion','slip')]
    V[pre+'_rotwall']=extra+[('boundaries.orificeRegion.motion','rotating'),('boundaries.orificeRegion.rpm',100.0)]
    V[pre+'_mrf']=extra+[('physics.rotation',True),('physics.rotationRpm',60.0),('boundaries.orificeRegion.motion','frame')]
    V[pre+'_symmetry']=extra+[('boundaries.fixedWalls.role','symmetry')]
    V[pre+'_backflow']=extra+[('boundaries.outlet.backflow','allow')]
    V[pre+'_robust']=extra+[('numerics.accuracy','robust')]
    V[pre+'_accurate']=extra+[('numerics.accuracy','accurate')]
    V[pre+'_trans_backward_adj']=extra+tr+[('numerics.timeScheme','backward'),('run.adjustTimeStep',True),('numerics.outerCorrectors',2)]
# laminar-turbulent transition: OpenFOAM's models, and those of libtransitionModels.so where the frame turns or the
# incoming turbulence is held (the default)
wr=[('boundaries.%s.wallTreatment'%w,t) for w,t in (('orificeRegion','resolved'),('fixedWalls','blended'))]
mrf=[('physics.rotation',True),('physics.rotationRpm',60.0),('boundaries.orificeRegion.motion','frame')]
ps1=[('boundaries.inlet.role','farField'),('boundaries.outlet.role','farField'),('boundaries.inlet.velocity',[3,0,0]),('boundaries.outlet.velocity',[3,0,0])]
for t,short in (('kOmegaSSTLM','lm'),('kkLOmega','kkl')):
    tm=[('physics.turbulence',t)]+wr
    V['inc_steady_'+t]=tm; V['inc_trans_'+t]=tr+tm
    V['inc_free_'+t]=tm+[('physics.holdTurbulence',False)]
    V['inc_mrf_'+t]=tm+mrf; V['inc_mrf_free_'+t]=tm+mrf+[('physics.holdTurbulence',False)]
    V['inc_farfield_'+t]=tm+ps1; V['inc_functions_'+t]=[('physics.turbulence',t)]
    V['inc_massflow_'+t]=tm+[('boundaries.inlet.role','massFlowInlet'),('boundaries.inlet.massFlow',5.0)]
    V['inc_inlet_viscosity_ratio_'+t]=tm+[('boundaries.inlet.turbulenceGiven','viscosityRatio'),('boundaries.inlet.viscosityRatio',10.0)]
V['comp_steady_kOmegaSSTLM']=comp+[('physics.turbulence','kOmegaSSTLM')]+wr
V['comp_trans_kOmegaSSTLM']=comp+tr+[('physics.turbulence','kOmegaSSTLM')]+wr
V['comp_mrf_kOmegaSSTLM']=comp+[('physics.turbulence','kOmegaSSTLM')]+wr+mrf
V['inc_simplec']=[('physics.turbulence','kOmegaSST')]+[('numerics.steadyCoupling','SIMPLEC'),('numerics.relaxU',0.9),('numerics.relaxTurbulence',0.9)]
V['inc_simplec_mrf']=[('physics.rotation',True),('physics.rotationRpm',60.0),('boundaries.orificeRegion.motion','frame')]+[('numerics.steadyCoupling','SIMPLEC'),('numerics.relaxU',0.9),('numerics.relaxTurbulence',0.9)]
V['inc_venkatakrishnan']=[('physics.turbulence','kOmegaSST'),('numerics.limiterType','venkatakrishnan')]
V['inc_venkatakrishnan_lsq']=[('physics.turbulence','kOmegaSST'),('numerics.limiterType','venkatakrishnan'),('numerics.gradient','leastSquares')]
V['inc_nonorth_uncorrected']=[('physics.turbulence','kOmegaSST'),('numerics.nonOrthCorrection','uncorrected')]
V['inc_nonorth_limited033']=[('physics.turbulence','kOmegaSST'),('numerics.nonOrthCorrection','limited033')]
V['comp_trans_nonorth_corrected']=comp+tr+[('numerics.nonOrthCorrection','corrected')]
# the gentle start (numerics.gentleStart): low relaxation for the whole run; with a rotating frame the speed ramped
# up over rotationRamp iterations (a table of omega in MRFProperties; incompressible only)
gs=[('numerics.gentleStart','on')]
V['inc_gentle_kOmegaSST']=[('physics.turbulence','kOmegaSST')]+gs
V['inc_mrf_gentle_ramp']=[('physics.turbulence','kOmegaSST'),('physics.rotation',True),('physics.rotationRpm',60.0),('boundaries.orificeRegion.motion','frame')]+gs+[('numerics.rotationRamp',10)]
V['comp_gentle_kOmegaSST']=comp+[('physics.turbulence','kOmegaSST')]+gs+[('numerics.gentleRelaxTurbulence',0.3)]
V['comp_mrf_gentle']=comp+[('physics.rotation',True),('physics.rotationRpm',60.0),('boundaries.orificeRegion.motion','frame')]+gs
V['inc_inlet_viscosity_ratio']=[('physics.turbulence','kOmegaSST'),('boundaries.inlet.turbulenceGiven','viscosityRatio'),('boundaries.inlet.viscosityRatio',10.0)]
V['inc_trans_inlet_viscosity_ratio_kEpsilon']=tr+[('physics.turbulence','kEpsilon'),('boundaries.inlet.turbulenceGiven','viscosityRatio'),('boundaries.inlet.viscosityRatio',10.0),('numerics.limiterType','venkatakrishnan')]
V['comp_sutherland_transonic_hotwall']=comp+[('physics.viscosityLaw','sutherland'),('physics.transonic',True),('boundaries.orificeRegion.thermal','temperature'),('boundaries.orificeRegion.T',350.0)]
V['inc_water']=[('physics.fluid','water')]
sup=[('physics.flow','supersonic'),('boundaries.inlet.role','supersonicInlet'),('boundaries.inlet.velocity',[0,0,500.0]),
     ('boundaries.outlet.role','supersonicOutlet'),('initial.U',[0,0,500.0])]
V['sup_inviscid']=sup+[('physics.inviscid',True)]
V['sup_laminar']=sup
V['sup_transient']=sup+[('physics.time','transient'),('run.adjustTimeStep',True),('run.maxCo',0.3)]
V['sup_robust_sutherland']=sup+[('numerics.accuracy','robust'),('physics.viscosityLaw','sutherland')]
V['sup_pressure_outlet']=sup+[('boundaries.outlet.role','pressureOutlet'),('boundaries.outlet.p',101325.0)]
# the density-based solver with total conditions at the inlet in a given direction, and in a rotating frame
# (add-ons of tools/solver/openfoam: the total-conditions inlet, shockFluidMRF, a wall standing still in the frame)
supTot=[('physics.flow','supersonic'),('boundaries.inlet.role','totalPressureInlet'),('boundaries.inlet.p0',150000.0),
        ('boundaries.inlet.direction','vector'),('boundaries.inlet.vector',[0,0,1.0]),('boundaries.outlet.role','pressureOutlet'),
        ('boundaries.outlet.p',100000.0),('initial.U',[0,0,50.0])]
V['sup_totalp_dir']=supTot
V['sup_mrf_totalp_dir']=supTot+[('physics.rotation',True),('physics.rotationRpm',6000.0),('boundaries.orificeRegion.motion','frame')]
V['sup_farfield']=[('physics.flow','supersonic'),('physics.inviscid',True),('boundaries.inlet.role','farField'),('boundaries.inlet.velocity',[0,0,500.0]),
     ('boundaries.outlet.role','supersonicOutlet'),('initial.U',[0,0,500.0])]
# the density-based solver's implicit step (add-on densityFluid, also for the central flux): automatic Courant
# number and the Venkatakrishnan reconstruction; in a rotating frame with total conditions at the inlet
imp=[('numerics.densityStepping','implicit')]
V['sup_implicit_hllc']=sup+[('numerics.densityFlux','hllc')]+imp
V['sup_mrf_implicit_central']=supTot+[('physics.rotation',True),('physics.rotationRpm',6000.0),('boundaries.orificeRegion.motion','frame')]+imp
# the characteristic open boundaries (numerics.densityOpenBoundaries, densityFluid in a stationary frame): total-pressure
# inlet and pressure outlet as type characteristic on p and U
V['sup_implicit_hllc_totalp']=supTot+[('numerics.densityFlux','hllc'),('numerics.densityOpenBoundaries','characteristic')]+imp
ps=[('physics.time','pseudo')]
# a body moved by the flow. The orifice plate as the body is only a start-up check of the files: it is no free
# body (it is joined to the pipe wall), so the mover runs dry here (the fluid's force left out). A real body in
# a flow is run by tests/solver/body_motion/solve.py and tests/solver/remesh/body_flow.py.
body=tr+[('physics.bodyMotion',True),('physics.bodyPatches',['orificeRegion']),('physics.bodyInner',0.001),('physics.bodyOuter',0.004),('numerics.outerCorrectors',2),
         ('physics.bodyTest',True),('physics.bodyRemesh',False)]
# (free about all three axes with products of inertia: under OpenFOAM 13 the setup refuses it, see body_frame in setup.py)
V['inc_body_6dof']=body+[('physics.bodyInertiaProducts',[0.1,0.05,0.02] if 'openfoam13' not in BASHRC else [0.0,0.0,0.0])]
V['inc_body_heave']=body+[('physics.bodyFreeX',False),('physics.bodyFreeY',False),('physics.bodyTurnX',False),('physics.bodyTurnY',False),('physics.bodyTurnZ',False),('physics.bodyGravity',[0,0,-9.81])]
V['inc_pseudo']=ps
V['comp_pseudo']=comp+ps
V['comp_pseudo_totalp']=comp+ps+[('boundaries.inlet.role','totalPressureInlet'),('boundaries.inlet.p0',102000.0)]
V['comp_pseudo_totalp_dir']=comp+ps+[('initial.U',[0,0,5]),('boundaries.inlet.role','totalPressureInlet'),('boundaries.inlet.p0',102000.0),('boundaries.inlet.direction','vector'),('boundaries.inlet.vector',[0,0,1])]


# conjugate heat transfer: a solid wall behind fixedWalls (tools/solver/cht.py), the fluid a gas or a liquid, with and
# without a turbulence model, steady and transient; the solid's outer surface adiabatic, at a temperature, or convecting
cw=[('boundaries.region0_to_solid_fixedWalls.role','wall')]
V['cht_air_laminar_transient']=cw+tr+[('physics.turbulence','laminar'),('solids.solid.T',350.0)]
V['cht_air_kOmegaSST_transient']=cw+tr+[('solids.solid.material','aluminium'),('solids.solid.boundaries.fixedWalls_top.thermal','temperature'),('solids.solid.boundaries.fixedWalls_top.T',350.0)]
V['cht_water_kOmegaSST_transient']=cw+tr+[('physics.fluid','water'),('physics.densityLaw','constant'),('solids.solid.boundaries.fixedWalls_top.thermal','convection')]
V['cht_air_kEpsilon_steady']=cw+[('physics.turbulence','kEpsilon'),('solids.solid.boundaries.fixedWalls_top.thermal','flux'),('solids.solid.boundaries.fixedWalls_top.q',500.0)]
V['comp_water_constant_density']=comp+[('physics.fluid','water'),('physics.densityLaw','constant')]
V['comp_water_constant_density_transient']=comp+tr+[('physics.fluid','water'),('physics.densityLaw','constant')]
# two fluids with a free surface (incompressibleVoF): water through the orifice, half the pipe filled at the start
vof=[('physics.flow','vof'),('initial.fillLevel',0.0)]
V['vof_laminar']=vof
V['vof_kOmegaSST']=vof+[('physics.turbulence','kOmegaSST')]
V['vof_WALE']=vof+[('physics.turbulence','WALE')]
V['vof_atmosphere']=vof+[('boundaries.outlet.role','atmosphere'),('boundaries.outlet.p0',0.0)]
V['vof_backflow']=vof+[('boundaries.outlet.backflow','allow')]
V['vof_inlet_level']=vof+[('boundaries.inlet.fluid','level'),('boundaries.inlet.level',0.0)]
V['vof_contact_angle_regions']=vof+[('boundaries.fixedWalls.wetting','angle'),('boundaries.fixedWalls.contactAngle',60.0),('initial.fill','none'),
                                    ('initial.regions',2),('initial.region1.shape','sphere'),('initial.region1.radius',5.0),
                                    ('initial.region2.shape','cylinder'),('initial.region2.point2',[0,0,10.0]),('initial.region2.radius',3.0)]
def one(name):
    d=OUT/name; shutil.rmtree(d,ignore_errors=True)
    if name.startswith('cht_'):
        # the fluid mesh as a case of its own first, then the case with the solid added
        import cht
        d0=OUT/(name+'_fluid'); shutil.rmtree(d0,ignore_errors=True); (d0/'constant').mkdir(parents=True); (d0/'system').mkdir()
        shutil.copytree(SRC/'constant/polyMesh', d0/'constant/polyMesh')
        for f in ('controlDict','fvSchemes','fvSolution'): shutil.copy(SRC/'system'/f, d0/'system'/f)
        try: cht.add_solid(d0, d, ['fixedWalls'], 0.002, layers=3, bashrc=BASHRC)
        except Exception as e: return name,'SOLID: %s'%e
    else:
        (d/'constant').mkdir(parents=True); (d/'system').mkdir()
        shutil.copytree(SRC/'constant/polyMesh', d/'constant/polyMesh')
    try:
        m=S.load(d)
        for p,v in base[:2]+V[name]: m=S.set_value(d,m,p,v)
        for p,v in base[2:]:
            try: m=S.set_value(d,m,p,v)
            except S.SetupError as e:
                if 'no setting' not in str(e): raise
        S.write(d,m)
    except Exception as e:
        return name,'SETUP: %s'%e
    # (two fluids: setFields places them first, as the run script does)
    r=subprocess.run(['bash','-c','source %s >/dev/null 2>&1; cd %s && %s%s > log.foamRun 2>&1'%(BASHRC,d,'setFields > log.setFields 2>&1 && ' if name.startswith('vof') else '','foamMultiRun' if name.startswith('cht_') else 'foamRun')])
    log=(d/'log.foamRun').read_text(errors='replace')
    if r.returncode==0 and re.search(r'^\s*End', log, re.M):
        steps=len(re.findall(r'^\s*Time = ', log, re.M)); nan=re.search(r'\bnan\b',log,re.I) is not None   # (the word: 'Venkatakrishnan' holds the letters)
        return name,'ok %d steps%s'%(steps,' NAN' if nan else '')
    m_=re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
    return name,'FAIL: '+(m_.group(1).replace('\n',' | ')[:260] if m_ else log[-200:])
if __name__=='__main__':
    names=[n for n in V if (len(sys.argv)<2 or any(a in n for a in sys.argv[1:]))]
    with ThreadPoolExecutor(8) as ex:
        res=list(ex.map(one,names))
    bad=[r for r in res if not r[1].startswith('ok') or 'NAN' in r[1]]
    print('%d of %d ok'%(len(res)-len(bad),len(res)))
    for n,r in bad: print(' ',n,'->',r)
    sys.exit(1 if bad else 0)
