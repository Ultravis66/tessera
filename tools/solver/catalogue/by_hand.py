#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""What was read by hand in the sources of OpenFOAM, for the models most used and where make_catalogue.py cannot see it.

Each line has the source file it comes from (under src/, the same in OpenFOAM 13 and 14 unless said). apply() puts the
lines into a finished catalogue as the last step: they win over what was read and what was tried.
"""
import re

FV = 'finiteVolume/'
SI = FV + 'interpolation/surfaceInterpolation/'
GR = FV + 'finiteVolume/gradSchemes/'
SN = FV + 'finiteVolume/snGradSchemes/'
DD = FV + 'finiteVolume/ddtSchemes/'

K01 = 'Coefficient k from 0 to 1. 1: fully bounded (stable, more diffusive); towards 0: closest to linear (less diffusive, may overshoot)'
BOUNDS = 'the lower and upper bound of the quantity, such as 0 1 for a fraction'
NONE = 'No arguments'
# (table, name, what to start with after the name, what it means, source)
SCHEMES = [
    ('surfaceInterpolationScheme', r'(limitedLinear|limitedCubic|Gamma)V?', '1', K01, SI + 'limitedSchemes/limitedLinear/limitedLinear.H, limitedCubic.H, Gamma.H'),
    ('surfaceInterpolationScheme', r'(limitedLinear|limitedCubic|Gamma)01', '1', K01 + '. For a quantity between 0 and 1', SI + 'limitedSchemes/Limited/Limited01.H'),
    ('surfaceInterpolationScheme', r'limited(LimitedLinear|LimitedCubic|Gamma)', '1 0 1', 'Three numbers: k from 0 to 1 (1: fully bounded), then ' + BOUNDS, SI + 'limitedSchemes/Limited/Limited.H'),
    ('surfaceInterpolationScheme', r'limited(VanLeer|VanAlbada|MUSCL)', '0 1', 'Two numbers: ' + BOUNDS, SI + 'limitedSchemes/Limited/Limited.H'),
    ('surfaceInterpolationScheme', 'Phi', '1', 'Coefficient k from 0 to 1 added to the limiter: 1 gives linear, 0 the most upwind-biased scheme', SI + 'limitedSchemes/Phi/Phi.H'),
    ('surfaceInterpolationScheme', 'filteredLinear2V?', '0.2 0', 'Two coefficients k and l, each from 0 to 1: k sets the upwind blending where the solution oscillates from cell to cell, 1 + l is the limiter threshold', SI + 'limitedSchemes/filteredLinear2/filteredLinear2.H'),
    ('surfaceInterpolationScheme', 'filteredLinear3V?', '0.2', 'Coefficient k from 0 to 1: upwind blending where the solution oscillates from cell to cell', SI + 'limitedSchemes/filteredLinear3/filteredLinear3.H'),
    ('surfaceInterpolationScheme', 'blended', '0.75', 'Linear blending factor (0: upwind, 1: linear)', SI + 'limitedSchemes/blended/blended.H'),
    ('surfaceInterpolationScheme', 'fixedBlended', '0.75 linear upwind', 'Blending factor from 0 to 1 and two schemes: the factor is the weight of the first scheme', SI + 'schemes/fixedBlended/fixedBlended.H'),
    ('surfaceInterpolationScheme', '(cellC|C)oBlended', '1 linear 10 upwind', 'Co1 scheme1 Co2 scheme2: below the Courant number Co1 the first scheme, above Co2 the second, blended in between (Co2 larger than Co1)', SI + 'schemes/CoBlended/CoBlended.H, cellCoBlended.H'),
    ('surfaceInterpolationScheme', 'clippedLinear', '0.5', 'A number above 0, at most 1: the cell size ratio (small to large) below which the weights are limited', SI + 'schemes/clippedLinear/clippedLinear.H'),
    ('surfaceInterpolationScheme', 'linearUpwindV?|LUST|cubic', 'grad(U)', 'The gradient it uses, as named under gradSchemes: grad(U) for U, grad(k) for k; default uses the default gradient scheme', SI + 'schemes/linearUpwind/linearUpwind.H, LUST.H, cubic.H'),
    ('surfaceInterpolationScheme', 'deferred|skewCorrected', 'linear', 'The underlying scheme', SI + 'schemes/deferred/deferred.H, skewCorrected.H'),
    ('surfaceInterpolationScheme', 'outletStabilised|phaseStabilised', 'linear', 'The scheme used where it does not switch to upwind', SI + 'schemes/outletStabilised/outletStabilised.H, phaseStabilised.H'),
    ('surfaceInterpolationScheme', 'limitWith', 'linear vanLeer', 'Two schemes: the scheme used, and a limited scheme (vanLeer, limitedLinear 1 ...) that provides the limiter', SI + 'limitedSchemes/limitWith/limitWith.H'),
    ('surfaceInterpolationScheme', 'limiterBlended', 'vanLeer linear linearUpwind grad(U)', 'Three schemes: a limited scheme whose limiter is the blending factor, the scheme for limiter = 1, the scheme for limiter = 0', SI + 'schemes/limiterBlended/limiterBlended.H'),
    ('surfaceInterpolationScheme', 'localBlended', 'linear upwind', 'Two schemes, blended by a field named after the quantity: <name>BlendingFactor, 1 for the first scheme. The case must have that field, or OpenFOAM stops', SI + 'schemes/localBlended/localBlended.H'),
    ('surfaceInterpolationScheme', 'weighted', 'weights', 'The name of a face field with the weights; the case must have it', SI + 'schemes/weighted/weighted.H'),
    ('surfaceInterpolationScheme', '(linear|biLinear|quadratic|quadraticLinear|linearPureUpwind|quadraticLinearUpwind|quadraticUpwind|cubicUpwind)Fit', '3', 'A number above 0: maximum deviation of the fit from linear (or upwind); larger values allow more, small values are more stable on a poor mesh', SI + 'schemes/FitData/FitData.H, CentredFitScheme.H, UpwindFitScheme.H'),
    ('surfaceInterpolationScheme', r'(MUSCL|Minmod|OSPRE|QUICK|SFCD|SuperBee|UMIST|vanAlbada|vanLeer)(V|01)?|downwind|upwind|filteredLinear|harmonic|linear|localM..|midPoint|pointLinear|reverseLinear', '', NONE, SI + 'limitedSchemes, schemes: the constructors with Istream'),
    ('gradScheme', 'Gauss', 'linear', 'The interpolation to the faces: linear', GR + 'gaussGrad/gaussGrad.H'),
    ('gradScheme', 'leastSquares|fourth|pointCellsLeastSquares|edgeCellsLeastSquares', '', NONE, GR + 'leastSquaresGrad/leastSquaresGrad.H, fourthGrad.H, LeastSquaresGrad.H'),
    ('gradScheme', '(cell|face)(MD)?Limited|cellLimited<Venkatakrishnan>', 'Gauss linear 1', 'The gradient scheme to be limited, then a number from 0 (no limit) to 1 (fully limited)', GR + 'limitedGradSchemes/cellLimitedGrad/cellLimitedGrad.H and beside it'),
    ('gradScheme', 'cellLimited<cubic>', '1.5 Gauss linear 1', 'A number above 1, the ratio above which the limiter is inactive (typical: 1.5), the gradient scheme to be limited, then a number from 0 (no limit) to 1 (fully limited)', GR + 'limitedGradSchemes/cellLimitedGrad/gradientLimiters/cubicGradientLimiter.H'),
    ('snGradScheme', 'corrected|uncorrected|orthogonal|faceCorrected', '', NONE, SN + 'correctedSnGrad/correctedSnGrad.H and beside it'),
    ('snGradScheme', 'phaseStabilised', 'corrected', 'The scheme whose correction is disabled where the phase is absent: corrected', SN + 'phaseStabilisedSnGrad/phaseStabilisedSnGrad.C'),
    ('snGradScheme', 'limited', 'corrected 0.33', 'The scheme to be limited and a number from 0 (no correction) to 1 (full correction): 0.33 for a poor mesh, 0.5 or more for a good one', SN + 'limitedSnGrad/limitedSnGrad.H'),
    ('snGradScheme', '(linear|quadratic)Fit', '3', 'A number above 0: maximum deviation of the fit from the two-cell difference; larger values allow more', SN + 'CentredFitSnGrad/CentredFitSnGradScheme.H'),
    ('laplacianScheme', 'Gauss', 'linear corrected', 'The interpolation of the diffusivity (linear, harmonic) and the scheme of the gradient normal to the faces (corrected, limited corrected 0.33, orthogonal)', FV + 'finiteVolume/laplacianSchemes/laplacianScheme/laplacianScheme.H'),
    ('ddtScheme', 'Euler|backward|steadyState|localEuler', '', NONE, DD + 'EulerDdtScheme/EulerDdtScheme.H and beside it'),
    ('ddtScheme', 'CrankNicolson', '0.9', 'A number from 0 (Euler) to 1 (pure Crank-Nicolson); typical: 0.9', DD + 'CrankNicolsonDdtScheme/CrankNicolsonDdtScheme.C'),
    ('ddtScheme', 'bounded', 'Euler', 'The underlying time scheme', DD + 'boundedDdtScheme/boundedDdtScheme.H'),
    ('ddtScheme', 'CoEuler', 'phi rho 1', 'The names of the flux and of the density, and the maximum Courant number', DD + 'CoEulerDdtScheme/CoEulerDdtScheme.H'),
    ('ddtScheme', 'SLTS', 'phi rho 0.9', 'The names of the flux and of the density, and the under-relaxation (above 0, at most 1)', DD + 'SLTSDdtScheme/SLTSDdtScheme.H'),
]


def yes(type=None, help=None, unit=None, **more):
    return {k: v for k, v in dict(type=type, help=help, unit=unit, required='yes', **more).items() if v is not None}


def no(type=None, help=None, unit=None, default=None, **more):
    return {k: v for k, v in dict(type=type, help=help, unit=unit, default=default, required='no', **more).items() if v is not None}


def known(type=None, help=None, unit=None, default=None, **more):
    """Says more about a setting where OpenFOAM has it, and makes none (for names that not every version has)."""
    return {k: v for k, v in no(type, help, unit, default, **more).items() if k != 'required'}


def when(cond, type=None, help=None, unit=None, **more):
    return {k: v for k, v in dict(type=type, help=help, unit=unit, required='sometimes', when=cond, **more).items() if v is not None}


ZONE = yes('cellZone', 'The cells it applies to: "all", the name of a cell zone, or a zone defined by a shape')
PHASE = no('word', 'The phase it applies to, in a multiphase flow')
FM, FC, FO = 'fvModels/general/', 'fvConstraints/', 'functionObjects/'
PF = FV + 'fields/fvPatchFields/'
DM = 'parallel/decompose/decompositionMethods/'
ABL = 'The wind is set in the file constant/atmosphericBoundaryLayerProperties (flowDir, zDir, Uref, Zref, z0, zGround), not here: add it under "A setting or a piece of text".'
FORCES = {'direction': None, 'cumulative': None, 'nu': None, 'patches': {'type': 'patchList', 'help': 'The patches over which the force is integrated'}, 'CofR': yes('vector', 'Reference point of the moment', 'm'),
          'rho': no('word', 'Name of the density field; rhoInf for incompressible flow', default='rho'), 'p': no('word', 'Name of the pressure', default='p'), 'U': no('word', 'Name of the velocity', default='U'), 'phase': PHASE,
          'pRef': no('scalar', 'Reference pressure, subtracted', 'as p', '0'), 'porosity': no('bool', 'Include the force on porous zones', default='no'), 'directForceDensity': no('bool', 'Read the force density from the field fD', default='no'),
          'fD': no('word', 'Name of the force density field', default='fD'), 'binData': no('dictionary', 'Force distribution in bins along a line: { nBin 20; direction (1 0 0); cumulative yes; }')}
PATCHES = {'patches': no('patchList', 'The walls it applies to; all walls if omitted'), 'patch': no('patch', 'A single wall, instead of patches')}
# (table, name (pattern), source, {keyword: {what is different} or None (it is no setting), ...}, further words for the entry). Further words:
# hint: a line for the person; checked: True when all its settings were compared with the source; asText: it cannot be given in a form
MODELS = [
    ('fvModel', 'heatSource', FM + 'heatSource/heatSource.C', {'cellZone': ZONE, 'q': {'unit': 'W/m3', 'help': 'Heat source per unit volume; either q or Q'}, 'Q': {'unit': 'W', 'help': 'Total heat source of the zone; either Q or q'}}, {'checked': True}),
    ('fvModel', 'semiImplicitSource', FM + 'semiImplicitSource/semiImplicitSource.C', {'cellZone': ZONE, 'volumeMode': yes('choice', 'absolute: the values are totals for the zone; specific: per m3', options=['absolute', 'specific']),
        'sources': yes('dictionary', 'One dictionary per field, with both numbers: U { explicit (10 0 0); implicit 0; } or h { explicit 100; implicit 0; }')}, {'checked': True}),
    ('fvModel', 'massSource', FM + 'massSource/massSource.C, massSourceBase.C', {'cellZone': ZONE, 'massFlowRate': yes('Function1<scalar>', 'Total mass source of the zone', 'kg/s'), 'rho': no('word', 'Name of the density', default='rho'), 'phase': PHASE},
        {'checked': True, 'hint': 'Every solved field (U, T, k ...) also needs the value carried by the mass source: add "Value a source brings in" for each of them, with the name of this source.'}),
    ('fvModel', 'volumeSource', FM + 'volumeSource/volumeSource.C', {'cellZone': ZONE, 'rho': None, 'alpha': no('word', 'Name of the volume fraction field of the phase'), 'phase': PHASE, 'volumetricFlowRate': yes('Function1<scalar>', 'Total volume source of the zone', 'm3/s')},
        {'hint': 'Every solved field (U, k ...) also needs the value carried by the volume source: add "Value a source brings in" for each of them, with the name of this source.', 'checked': True}),
    ('fvModel', 'actuationDisk', FM + 'actuationDisk/actuationDisk.C', {'cellZone': ZONE, 'diskDir': yes('vector', 'Direction of the axis of the disk'), 'Cp': yes('scalar', 'Power coefficient, above 0', '-'), 'Ct': yes('scalar', 'Thrust coefficient, above 0', '-'),
        'diskArea': yes('scalar', 'Disk area inside the mesh: for a sector, half or 2D model only that part, otherwise the thrust of the full disk is applied. ("Actuator disk" under Porous media and sources calculates it automatically.)', 'm2'), 'upstreamPoint': yes('point', 'A point inside the mesh, upstream of the disk, where the free-stream velocity is sampled', 'm'), 'U': no('word', 'Name of the velocity', default='U'), 'phase': PHASE}, {'checked': True}),
    ('fvConstraint', 'limitTemperature', FC + 'limitTemperature/limitTemperature.C', {'cellZone': ZONE, 'min': yes('scalar', 'Minimum temperature', 'K'), 'max': yes('scalar', 'Maximum temperature', 'K'), 'field': no('word', 'The energy field, if different from that of the solver'), 'phase': PHASE}, {'checked': True}),
    ('fvConstraint', 'limitMag', FC + 'limitMag/limitMag.C', {'cellZone': ZONE, 'field': yes('word', 'The field whose magnitude is limited, such as U'), 'max': yes('scalar', 'Maximum magnitude, in the unit of the field')}, {'checked': True}),
    ('fvConstraint', 'fixedTemperature', FC + 'fixedTemperature/fixedTemperature.C', {'cellZone': ZONE, 'mode': yes('choice', 'uniform: a constant temperature, specified here; lookup: the temperature of a field', options=['uniform', 'lookup']),
        'temperature': when('mode is uniform', 'Function1<scalar>', 'The fixed temperature', 'K'), 'T': no('word', 'With mode lookup: the name of the field', default='T'), 'phase': PHASE,
        'fraction': no('Function1<scalar>', 'Fraction of the cells it acts on vs time, 0 to 1; all if omitted')}, {'checked': True}),
    ('fvConstraint', 'meanVelocityForce', FC + 'meanVelocityForce/meanVelocityForce.C', {'gradient': None, 'cellZone': ZONE, 'Ubar': yes('vector', 'The target mean velocity', 'm/s'), 'U': no('word', 'Name of the velocity', default='U'),
        'relaxation': no('scalar', 'Relaxation factor of the pressure gradient, 0 to 1', default='1')}, {'checked': True}),
    ('functionObject', 'forces', FO + 'forces/forces/forces.C, forcesBase.C', dict(FORCES, rhoInf=when('rho is rhoInf', 'scalar', 'The density of the fluid', 'kg/m3')), {'checked': True}),
    ('functionObject', 'forceCoeffs', FO + 'forces/forceCoeffs/forceCoeffs.C, forcesBase.C', dict(FORCES, liftDir=yes('vector', 'Lift direction'), dragDir=yes('vector', 'Drag direction'), pitchAxis=yes('vector', 'Pitching moment axis'),
        magUInf=yes('scalar', 'Free-stream velocity', 'm/s'), rhoInf=yes('scalar', 'Free-stream density', 'kg/m3'), lRef=yes('scalar', 'Reference length for the moment', 'm'), Aref=yes('scalar', 'Reference area', 'm2')), {'checked': True}),
    ('functionObject', 'probes', 'sampling/probes/probes.C', {'fields': yes('wordList', 'The fields to sample: (p U)'), 'probeLocations': yes('pointField', 'The points: ((0 0 0) (1 0 0))', 'm'), 'fixedLocations': no('bool', 'The points remain fixed when the mesh moves', default='yes'),
        'interpolationScheme': no('word', 'cell: cell value; cellPoint: interpolated', default='cell')}, {'checked': True}),
    ('functionObject', 'surfaceFieldValue', FO + 'field/fieldValues/surfaceFieldValue/surfaceFieldValue.C', {'fields': yes('wordList', 'The fields: (p) or (phi) for the flow'), 'writeFields': yes('bool', 'Also write the values of all faces'), 'operation': yes(),
        'surfaceFormat': when('writeFields is yes', 'model', 'File format of the values of the faces', table='surfaceWriter'), 'weightField': no('word', 'Weighting field, such as phi'), 'weightFields': no('wordList', 'Several weighting fields')}, {'checked': True}),
    ('functionObject', 'volFieldValue', FO + 'field/fieldValues/volFieldValue/volFieldValue.C', {'cellZone': ZONE, 'fields': yes('wordList', 'The fields: (p T)'), 'writeFields': yes('bool', 'Also write the values of all cells'), 'operation': yes(),
        'weightField': no('word', 'Weighting field'), 'weightFields': no('wordList', 'Several weighting fields'), 'scaleFactor': no('scalar', 'The result is multiplied by it', default='1')}, {'checked': True}),
    ('functionObject', 'fieldAverage', FO + 'field/fieldAverage/fieldAverage.C', {'fields': yes(None, 'The fields: (U p), or with a dictionary for each'), 'mean': no('bool', 'The mean', default='yes'), 'prime2Mean': no('bool', 'The mean square of the fluctuations (prime2Mean)', default='no'),
        'base': no('choice', 'Averaging base: time or iterations', default='time', options=['time', 'iter']), 'window': no('scalar', 'Length of the moving averaging window, s or steps; if omitted, averaging since the start'), 'restartPeriod': when('periodicRestart is yes', 'scalar', 'Time between two restarts', 's')}, {'checked': True}),
    ('functionObject', 'yPlus', FO + 'field/yPlus/yPlus.C', {'phase': PHASE}, {'checked': True}),
    ('functionObject', 'wallShearStress', FO + 'field/wallShearStress/wallShearStress.C', dict(PATCHES, phase=PHASE), {'checked': True}),
    ('functionObject', 'wallHeatFlux', FO + 'field/wallHeatFlux/wallHeatFlux.C', dict(PATCHES, phase=PHASE), {'checked': True}),
    ('functionObject', 'scalarTransport', FO + 'solvers/scalarTransport/scalarTransport.C', {'field': no('word', 'Name of the scalar; its file 0/<field> must be there', default='s'), 'diffusivity': yes('choice', 'none, constant (D) or viscosity (alphal and alphat times the viscosity)', options=['none', 'constant', 'viscosity']),
        'D': when('diffusivity is constant', 'scalar', 'Diffusivity', 'm2/s'), 'alphal': when('diffusivity is viscosity', 'scalar', 'Multiplier of the laminar viscosity', '-'), 'alphat': when('diffusivity is viscosity', 'scalar', 'Multiplier of the turbulent viscosity', '-')}, {'checked': True}),
    ('functionObject', 'age', FO + 'solvers/age/age.C', {'diffusion': no('bool', 'Include turbulent diffusion', default='no'), 'tolerance': no('scalar', 'Convergence tolerance (absolute residual)', default='1e-5'), 'phi': no('word', 'Name of the flux', default='phi'),
        'rho': no('word', 'Name of the density', default='rho'), 'schemesField': no('word', 'Field name used to look up the schemes', default='age'), 'solverField': {'help': 'Field name used to look up the linear solver'}}, {'checked': True}),
    ('fvPatchField', 'fixedMean', PF + 'derived/fixedMean/fixedMeanFvPatchField.C', {'meanValue': yes('Function1<Type>', 'Patch average; the profile is mapped from the interior flow')}, {'checked': True}),
    ('fvPatchField', 'uniformTotalPressure', PF + 'derived/uniformTotalPressure/uniformTotalPressureFvPatchScalarField.C', {'p0': yes('Function1<scalar>', 'Total pressure vs time'), 'U': no('word', 'Name of the velocity', default='U'), 'phi': no('word', 'Name of the flux', default='phi'),
        'rho': no('word', 'Name of the density', default='rho'), 'psi': no('word', 'Name of the compressibility field, for high-speed gas flow; none for incompressible', default='none'), 'gamma': no('scalar', 'Ratio of specific heats; needed when psi is given', '-')}, {'checked': True}),
    ('fvPatchField', 'pressureInletOutletVelocity', PF + 'derived/pressureInletOutletVelocity/pressureInletOutletVelocityFvPatchVectorField.C', {'phi': no('word', 'Name of the flux', default='phi'), 'tangentialVelocity': no(None, 'Tangential velocity where the flow enters', 'm/s')}, {'checked': True}),
    ('fvPatchField', 'flowRateInletVelocity', PF + 'derived/flowRateInletVelocity/flowRateInletVelocityFvPatchVectorField.C', {'rho': no('word', 'With massFlowRate: the name of the density field; rhoInlet is used if it is not available', default='rho'),
        'rhoInlet': no('scalar', 'With massFlowRate: density for initialisation, or for incompressible flow', 'kg/m3'), 'alpha': no('word', 'Name of the volume fraction field, in a multiphase flow'), 'profile': no('Function1<scalar>', 'Velocity profile vs normalised wall distance, 0 to 1: laminarBL or turbulentBL')}, {'checked': True}),
    ('fvPatchField', 'externalTemperature', 'ThermophysicalTransportModels/coupledThermophysicalTransportModels/externalTemperature/externalTemperatureFvPatchScalarField.C', {'value': yes('field<scalar>', 'Initial temperature: uniform 300', 'K'), 'Q': no('Function1<scalar>', 'Total heat flow into the domain', 'W'),
        'q': no('Function1<scalar>', 'Heat flux into the domain', 'W/m2'), 'h': no(None, 'External heat transfer coefficient: uniform 10', 'W/m2/K'), 'emissivity': no('scalar', 'External emissivity, 0 to 1'), 'Ta': when('h is given or emissivity is given', 'Function1<scalar>', 'Ambient temperature', 'K'),
        'relaxation': no('scalar', 'Relaxation factor of the wall temperature, 0 to 1', default='1'), 'qr': no('word', 'Name of the radiative heat flux, if radiation is modelled'), 'qrRelaxation': no('scalar', 'Relaxation factor of the radiative heat flux, 0 to 1', default='1')}, {'checked': True}),
    ('fvPatchField', 'atmosphericBoundaryLayer(Velocity|TurbulentKineticEnergy|TurbulentEpsilon)', 'atmosphericModels/derivedFvPatchFields, atmosphericModels/atmosphericBoundaryLayer/atmosphericBoundaryLayer.C (OpenFOAM 14)', {'phi': no('word', 'Name of the flux', default='phi')}, {'checked': True, 'hint': ABL}),
    ('fvPatchField', 'nutAtmosphericBoundaryLayerWallFunction', 'atmosphericModels/derivedFvPatchFields/nutAtmosphericBoundaryLayerWallFunction/nutAtmosphericBoundaryLayerWallFunctionFvPatchScalarField.C (OpenFOAM 14)', {}, {'hint': 'The roughness z0 of the ground is read from the file constant/atmosphericBoundaryLayerProperties: add it under "A setting or a piece of text".'}),
    ('fvPatchField', 'prghTotalHydrostaticPressure', PF + 'derived/prghTotalHydrostaticPressure/prghTotalHydrostaticPressureFvPatchScalarField.C, thermophysicalModels/basic/fluidThermo/hydrostaticInitialisation.C', {},
        {'hint': 'Needs the field ph_rgh, which OpenFOAM only makes with hydrostaticInitialisation yes; under PIMPLE in system/fvSolution: add that under "A setting or a piece of text".'}),
    ('generalisedNewtonianViscosityModel', 'BirdCarreau|CrossPowerLaw|HerschelBulkley|powerLaw|Casson', 'MomentumTransportModels/momentumTransportModels/laminar/generalisedNewtonian/generalisedNewtonianViscosityModels/BirdCarreau/BirdCarreau.C and beside it', {
        'n': known('scalar', 'Power-law index; below 1 shear-thinning'), 'nuInf': known('scalar', 'Infinite-shear viscosity', 'm2/s'), 'nuMin': known('scalar', 'Minimum viscosity', 'm2/s'), 'nuMax': known('scalar', 'Maximum viscosity. At very low shear rates the model gives very large values, which are limited to this value: about 100 times the largest viscosity elsewhere. Much higher values cause divergence', 'm2/s'),
        'tau0': known('scalar', 'Yield stress divided by density', 'm2/s2')}, {}),
    ('generalisedNewtonianViscosityModel', 'CrossPowerLaw', 'the same, CrossPowerLaw/CrossPowerLaw.C', {'n': yes('scalar', 'Exponent of the model; larger values give stronger shear-thinning')}, {}),
    ('generalisedNewtonianViscosityModel', 'BirdCarreau', 'the same, BirdCarreau/BirdCarreau.C', {'k': {'type': 'scalar', 'help': 'Characteristic time: shear-thinning above the shear rate 1/k', 'unit': 's', 'required': 'one of'}, 'a': no('scalar', 'Sharpness of the transition', '-', '2'),
        'tauStar': {'type': 'scalar', 'help': 'Instead of k: critical stress divided by density for the onset of shear-thinning', 'unit': 'm2/s2', 'required': 'one of'}}, {'oneOf': [[['k'], ['tauStar']]]}),
    ('generalisedNewtonianViscosityModel', 'CrossPowerLaw', 'the same, CrossPowerLaw/CrossPowerLaw.C', {'m': {'type': 'scalar', 'help': 'Characteristic time: shear-thinning above the shear rate 1/m', 'unit': 's', 'required': 'one of'},
        'tauStar': {'type': 'scalar', 'help': 'Instead of m: critical stress divided by density for the onset of shear-thinning', 'unit': 'm2/s2', 'required': 'one of'}}, {'oneOf': [[['m'], ['tauStar']]]}),
    ('generalisedNewtonianViscosityModel', 'HerschelBulkley|powerLaw', 'the same, HerschelBulkley/HerschelBulkley.C, powerLaw/powerLaw.C', {'k': yes('scalar', 'Consistency index divided by density: the viscosity at a shear rate of 1/s, in m2/s times s^(n-1)')}, {}),
    ('generalisedNewtonianViscosityModel', 'Casson', 'the same, Casson/Casson.C', {'m': yes('scalar', 'Infinite-shear viscosity of the model', 'm2/s')}, {}),
    ('fvModel', 'OUForce', 'randomProcesses/OUForce/OUForce.C, processes/OUprocess/OUprocess.C, Kmesh/Kmesh.C', {'alpha': yes('scalar', 'Inverse correlation time of the forcing', '1/s'), 'sigma': yes('scalar', 'Amplitude of the random forcing'),
        'kUpper': yes('scalar', 'Largest forced wave number (2 pi / length)', '1/m'), 'kLower': yes('scalar', 'Smallest forced wave number', '1/m')}, {'hint': 'Only for a box of uniform cells with 2, 4, 8, 16, 32 ... cells along x, y and z, as for homogeneous turbulence in a periodic box: OpenFOAM stops on any other mesh.'}),
    ('fvPatchField', 'semiPermeableBaffleMassFraction|adsorptionMassFraction', 'specieTransfer/derivedFvPatchFields/specieTransferMassFraction/specieTransferMassFractionFvPatchScalarField.C', {
        'c': no('scalar', 'Transfer coefficient, in kg/m2/s per unit of the property; 0 for an impermeable species', default='0'),
        'property': when('c is not 0', 'choice', 'Driving quantity of the transfer', options=['massFraction', 'moleFraction', 'molarConcentration', 'partialPressure']), 'value': yes('field<scalar>', 'Initial mass fraction: uniform 0', '-')}, {}),
    ('fvModel', 'waveForcing', 'waves/fvModels/waveForcing/waveForcing.C, forcing.C', {'lambda': {'type': 'scalar', 'help': 'Forcing coefficient: rate at which the difference is removed, per second', 'unit': '1/s', 'required': 'one of'},
        'lambdaCoeff': {'type': 'scalar', 'help': 'Instead of lambda: dimensionless coefficient, about 2; requires scale, origin and direction', 'unit': '-', 'required': 'one of'},
        'lambdaBoundary': no('scalar', 'With lambda: coefficient in the boundary cells', '1/s', '0'), 'lambdaBoundaryCoeff': no('scalar', 'With lambdaCoeff: coefficient in the boundary cells', '-', '0'),
        'scale': no('Function1<scalar>', 'Ramp from 0 to 1 vs distance; only together with origin and direction', '-'), 'origin': no('vector', 'Start of the zone', 'm'), 'direction': no('vector', 'Direction of increasing strength'),
        'origins': no(None, 'Several values: ((0 0 0) (1 0 0))', 'm'), 'directions': no(None, 'One value for each')}, {'oneOf': [[['lambda'], ['lambdaCoeff']]], 'checked': True}),
    ('fvModel', 'isotropicDamping|verticalDamping', 'waves/fvModels/isotropicDamping/isotropicDamping.C, verticalDamping.C, forcing.C', {'lambda': yes('scalar', 'Damping coefficient: rate at which the motion is damped, per second', '1/s'),
        'lambdaBoundary': no('scalar', 'Coefficient in the boundary cells', '1/s', '0'), 'scale': no('Function1<scalar>', 'Ramp from 0 to 1 vs distance; only together with origin and direction', '-'),
        'origin': no('vector', 'Start of the zone', 'm'), 'direction': no('vector', 'Direction of increasing strength'), 'origins': no(None, 'Several values: ((0 0 0) (1 0 0))', 'm'), 'directions': no(None, 'One value for each')}, {}),
    ('functionObject', 'layerAverage', FO + 'field/layerAverage/layerAverage.C', {'patches': no('patchList', 'The patches from which the layers are extruded; specify patches or zones'), 'zones': no('wordReList', 'The face zones from which the layers are extruded; specify zones or patches')}, {}),
    ('fvPatchField', 'advective', PF + 'derived/advective/advectiveFvPatchField.C', {'phi': no('word', 'Name of the flux', default='phi'), 'rho': no('word', 'Name of the density', default='rho'), 'lInf': no('scalar', 'Relaxation length towards fieldInf', 'm'),
        'fieldInf': when('lInf is given', None, 'Far-field value')}, {'checked': True}),
    ('fvPatchField', 'waveTransmissive', PF + 'derived/waveTransmissive/waveTransmissiveFvPatchField.C, advectiveFvPatchField.C', {'gamma': yes('scalar', 'Ratio of specific heats (air: 1.4)', '-'), 'psi': no('word', 'Name of the compressibility', default='psi'), 'phi': no('word', 'Name of the flux', default='phi'),
        'rho': no('word', 'Name of the density', default='rho'), 'lInf': no('scalar', 'Relaxation length towards fieldInf', 'm'), 'fieldInf': when('lInf is given', None, 'Far-field value')}, {'checked': True}),
    ('fvModel', 'buoyancyForce|buoyancyEnergy', FM + 'buoyancyForce/buoyancyForce.C, buoyancyEnergy.C', {'phase': PHASE, 'U': no('word', 'Name of the velocity', default='U')}, {'checked': True, 'hint': 'Gravity is read from constant/g.'}),
    ('fvModel', 'radialActuationDisk', FM + 'radialActuationDisk/radialActuationDisk.C, actuationDisk.C', {'cellZone': ZONE, 'diskDir': yes('vector', 'Direction of the axis of the disk'), 'Cp': yes('scalar', 'Power coefficient, above 0', '-'), 'Ct': yes('scalar', 'Thrust coefficient, above 0', '-'),
        'diskArea': yes('scalar', 'Disk area inside the mesh: for a sector, half or 2D model only that part, otherwise the thrust of the full disk is applied. ("Actuator disk" under Porous media and sources calculates it automatically.)', 'm2'), 'upstreamPoint': yes('point', 'A point inside the mesh, upstream of the disk, where the free-stream velocity is sampled', 'm'), 'U': no('word', 'Name of the velocity', default='U'), 'phase': PHASE,
        'coeffs': yes(None, 'Three numbers a b c of the thrust over the radius r, a + b r^2 + c r^4: (0.1 0.5 0.01)')}, {'checked': True}),
    ('fvModel', '(rigidBody)?[pP]ropellerDisk', 'fvModels/propellerDisk/propellerDisk.C, rigidBodyPropellerDisk.C', {'cellZone': ZONE, 'normal': yes('vector', 'Direction of the axis of the propeller'), 'n': yes('scalar', 'Rotational speed; negative for reverse rotation', '1/s'),
        'dPropeller': yes('scalar', 'Diameter of the propeller', 'm'), 'dHub': yes('scalar', 'Diameter of the hub', 'm'), 'phase': PHASE, 'U': no('word', 'Name of the velocity', default='U'), 'centre': no('vector', 'Centre of the disk; if omitted, the centre of the zone', 'm'),
        'propellerCurve': yes(None, 'KT and KQ vs advance ratio J: { type table; values ((0.1 (0.33 0.037)) (0.8 (0.035 0.009))); }'), 'adjustment': {'help': 'Adjust n until thrust balances resistance; requires forces, deltaTStar, Tmin, sfc, startTime and nFraction'}}, {}),
    ('fvModel', 'propellerDisk', 'fvModels/propellerDisk/propellerDisk.C', {}, {'checked': True}),
    ('fvModel', 'heatTransfer', 'fvModels/interRegion/heatTransfer/heatTransfer.C, heatTransferAv.C, constant.C', {'cellZone': ZONE, 'semiImplicit': yes('bool', 'yes: more stable'), 'Ta': yes('scalar', 'Ambient temperature', 'K'), 'phase': PHASE, 'T': no('word', 'Name of the temperature', default='T'),
        'AoV': yes('scalar', 'Heat transfer area per unit volume (or the field constant/AoV)', '1/m'), 'heatTransferCoefficientModel': yes('model', 'constant: one number, htc'), 'htc': when('heatTransferCoefficientModel is constant', 'scalar', 'Heat transfer coefficient (or the field constant/htc)', 'W/m2/K')}, {'checked': True}),
    ('fvModel', '(interRegionH|h)eatTransfer', 'fvModels/interRegion/heatTransfer/heatTransferAv/heatTransferAv.C ("Av" or "AoV", or a field of that name in constant)', {'Av': None, 'AoV': yes('scalar', 'Heat transfer area per unit volume (or the field constant/AoV)', '1/m')}, {}),
    ('functionObject', 'wallHeatTransferCoeff', 'functionObjects/field/wallHeatTransferCoeff/wallHeatTransferCoeff.C, kappaEff.C, ReynoldsAnalogy.C', {'model': yes('model', 'kappaEff: from the turbulent conductivity at the wall; ReynoldsAnalogy: from the wall friction'),
        'Pr': when('model is kappaEff', 'scalar', 'Prandtl number of the fluid', '-'), 'Prt': when('model is kappaEff', 'scalar', 'Turbulent Prandtl number, typically 0.85', '-'), 'Prl': None,
        'Lchar': no('scalar', 'With kappaEff: characteristic length; if omitted, the result is a conductivity', 'm'), 'Uref': when('model is ReynoldsAnalogy', 'scalar', 'Reference velocity', 'm/s'),
        'rho': {'help': 'Density, for incompressible flow without a thermophysical model'}, 'Cp': {'help': 'Heat capacity, for incompressible flow without a thermophysical model'}}, {}),
    ('LESdelta', 'smooth|vanDriest|Prandtl', 'MomentumTransportModels/momentumTransportModels/LES/LESdeltas/*/*.C (typeDict, LESdelta::New)', {'geometricDelta': None, 'delta': dict(yes('model', 'The base filter width, such as cubeRootVol'), table='LESdelta')}, {}),
    ('fvModel', '(compressible::|multiphaseEuler::)?(VoFC|c)avitation', 'twoPhaseModels/*/cavitationModel', {'model': {'help': 'Vaporisation and condensation rate coefficient'}}, {}),
    ('cavitationModel', '.*', 'twoPhaseModels/*/cavitationModel/cavitationModel.C', {'liquid': yes('word', 'Name of the liquid phase')}, {}),
    ('cavitationModel', 'Kunz|Merkle', 'twoPhaseModels/*/Kunz/Kunz.C, Merkle/Merkle.C', {'UInf': yes('scalar', 'Free-stream velocity', 'm/s')}, {}),
    ('zoneGenerator', 'union|intersection|difference|invert|cell|face|point', 'meshTools/zoneGenerators (zoneGeneratorList)', {'<zone>': yes('dictionary', 'The zones it operates on, in sequence: the name of an existing zone (rotor;), or a dictionary that creates one: a { type box; zoneType cell; box (0 0 0) (1 1 1); }')}, {}),
    ('zoneGenerator', 'periodic|flip|orient|normal', 'meshTools/zoneGenerators (autoPtr<zoneGenerator>)', {'<zone>': yes('dictionary', 'The zone it operates on: the name of an existing zone (rotor;), or a dictionary that creates one')}, {}),
    ('RAS|LES', '.*', 'MomentumTransportModels/momentumTransportModels/RAS/RASModel/RASModel.C, LES/LESModel/LESModel.C', {'kMin': {'type': 'scalar', 'help': 'Lower limit of k', 'unit': 'm2/s2', 'defaultNote': 'a very small number'},
        'nutMaxCoeff': {'type': 'scalar', 'help': 'Maximum turbulent-to-laminar viscosity ratio', 'unit': '-', 'default': '1e5'}, 'delta': {'type': 'model', 'table': 'LESdelta', 'help': 'The filter width model: cubeRootVol is standard'},
        'filter': {'type': 'model', 'table': 'LESfilter', 'help': 'The test filter of the dynamic procedure: simple is standard'}}, {}),
    ('LES', '.*', 'MomentumTransportModels/momentumTransportModels/LES/LESeddyViscosity/LESeddyViscosity.C', {'Ck': {'type': 'scalar', 'unit': '-', 'default': '0.094', 'help': 'Model constant'}, 'Ce': {'type': 'scalar', 'unit': '-', 'default': '1.048', 'help': 'Model constant'}}, {}),
    ('laminar', 'Maxwell|Giesekus|PTT', 'MomentumTransportModels/momentumTransportModels/laminar/Maxwell/Maxwell.C, Giesekus/Giesekus.C, PTT/PTT.C', {'nuM': {'type': 'scalar', 'unit': 'm2/s', 'help': 'Viscosity of the polymer'}, 'lambda': {'type': 'scalar', 'unit': 's', 'help': 'Relaxation time'},
        'alphaG': {'type': 'scalar', 'unit': '-', 'help': 'Mobility factor of Giesekus'}, 'epsilon': {'type': 'scalar', 'unit': '-', 'help': 'Model constant: extensibility of the polymer'},
        'modes': no('dictionary', 'Multiple modes instead of the values above: ( { lambda 0.01; } { lambda 0.04; } )')}, {}),
    ('fvPatchField', '(filmC|c)ontactAngle', 'twoPhaseModels/interfaceProperties/contactAngleModels/contactAngleModel/contactAngleModelNew.C', {'theta0': {'type': 'scalar', 'unit': 'deg', 'help': 'The contact angle. For a varying angle, as text: contactAngle { type dynamic; ... } instead'}}, {}),
    ('fvPatchField', 'JohnsonJacksonParticle(Slip|Theta)', 'multiphaseEuler/momentumTransportModels/derivedFvPatchFields', {'muF': None, 'sigma': None}, {}),
    ('fvPatchField', 'JohnsonJacksonParticleSlip', 'multiphaseEuler/momentumTransportModels/derivedFvPatchFields/JohnsonJacksonParticleSlip', {'restitutionCoefficient': None}, {}),
    ('fvPatchField', 'mappedInternalValue', 'meshTools/mappedPatches/mappedInternalPatchBase/mappedInternalPatchBase.C, mappedInternalValueFvPatchField.C', {'offset': yes('vector', 'Offset from the patch to the interior location where the values are sampled (only a patch of type mappedInternal takes it from the mesh)', 'm'),
        'distance': no('scalar', 'Instead of offset: distance along the patch normal', 'm'), 'offsetMode': None, 'neighbourRegion': no('word', 'The region the values are sampled from, if different')}, {}),
    ('fvPatchField', 'mappedValue', 'meshTools/mappedPatches/mappedPatchBase, mappedValueFvPatchField.C ("neither a mapper specified nor is the patch of")', {'neighbourPatch': yes('patch', 'The patch the values are mapped from'), 'neighbourRegion': no('word', 'Region of that patch, if different'),
        'sampleRegion': None, 'samplePatch': None}, {}),
    ('fvPatchField', 'semiPermeableBaffleMassFraction', 'thermophysicalTransportModels', {'neighbourPatch': None}, {}),
    ('fvPatchField', 'interstitialInletVelocity', PF + 'derived/interstitialInletVelocity', {'alpha': {'help': 'Name of the volume fraction of this phase, such as alpha.particles'}, 'inletVelocity': {'help': 'Superficial velocity over the whole inlet (not the phase velocity)'}}, {}),
    ('fvModel', 'isotropicDamping', 'waves/fvModels/isotropicDamping/isotropicDamping.C', {'value': yes('vector', 'Target velocity: (0 0 0)', 'm/s')}, {}),
    ('fvModel', 'rotorDisk', 'fvModels/rotorDisk/rotorDisk.C, bladeModel/bladeModel.C', {'data': yes('dictionary', 'For each radial station the profile and (radius twist chord): ( (profile1 (0.1 -6 0.02)) (profile1 (0.25 -6 0.02)) )', within='blade'), 'profiles': {'help': 'One dictionary for each profile: { profile1 { type lookup; data ((-90 0.21 1.45) ...); } } with angle, drag and lift coefficient'},
        'inletFlowType': {'help': 'local: local flow velocity; fixed: a constant velocity; surfaceNormal: a constant velocity normal to the disk'}, 'refDirection': {'help': 'Reference direction of the azimuth angle'}, 'rhoInf': None, 'rpm': None, 'omega': {'help': 'Rotational speed; "1000 [rpm]" is also accepted'},
        'beta0': {'help': 'Coning angle'}, 'beta1c': {'help': 'Lateral flapping'}, 'beta2s': {'help': 'Longitudinal flapping'}, 'geometryMode': {'help': 'specified: centre and axis are user-defined; auto: from the zone'}}, {}),
    ('functionObject', 'comfort', 'functionObjects/field/comfort/comfort.C', {'Trad': dict(no('scalar', 'Temperature of the radiating walls; if omitted, the mean wall temperature', 'K'), default='', defaultNote='mean wall temperature'), 'pSat': {'help': 'Saturation pressure of water; 0: calculated from the temperature', 'default': '0'}}, {}),
    ('functionObject', 'nearWallFields', 'functionObjects/field/nearWallFields/nearWallFields.C', {'patches': {'required': 'one of'}, 'patch': {'required': 'one of'}}, {}),
    ('linearSolver', 'GAMG', 'OpenFOAM/matrices/lduMatrix/solvers/GAMG/GAMGSolver.C', {'smoother': yes('model', 'GaussSeidel is standard', table='smoother'), 'agglomerator': no('model', 'Agglomeration method', default='faceAreaPair', table='GAMGAgglomeration'),
        'cacheAgglomeration': known('bool', 'Cache the agglomeration between time steps', default='yes'), 'nPreSweeps': known('label', 'Pre-smoothing sweeps', default='0'), 'preSweepsLevelMultiplier': known('label', 'Sweep multiplier per coarser level', default='1'),
        'maxPreSweeps': known('label', 'Maximum pre-smoothing sweeps', default='4'), 'nPostSweeps': known('label', 'Post-smoothing sweeps', default='2'), 'postSweepsLevelMultiplier': known('label', 'Sweep multiplier per coarser level', default='1'),
        'maxPostSweeps': known('label', 'Maximum post-smoothing sweeps', default='4'), 'nFinestSweeps': known('label', 'Sweeps on the finest level', default='2'), 'interpolateCorrection': known('bool', 'Interpolate the correction between the levels', default='no'),
        'scaleCorrection': dict(known('bool', 'Scale the correction of each level'), defaultNote='yes for a symmetric matrix (pressure), else no'), 'directSolveCoarsest': known('bool', 'Solve the coarsest level directly', default='no'),
        'mergeLevels': known('label', 'Merged levels per coarsening step', default='1'), 'minCellsPerProcessor': known('label', 'Cells per core on the coarsest level', default='10'), 'nCellsInCoarsestLevel': known('label', 'Keyword used before OpenFOAM 14 (also accepted by 14)', default='10'),
        'algebraicGAMGAgglomerationLibs': None, 'geometricGAMGAgglomerationLibs': None}, {}),
    ('linearSolver', 'GAMG|smoothSolver|P(BiC|C)G(Stab)?', 'OpenFOAM/matrices/lduMatrix/lduMatrix/lduMatrixSolver.C', {'tolerance': no('scalar', 'Convergence tolerance (absolute residual)', default='1e-6'), 'relTol': no('scalar', 'Relative tolerance: stops when the residual has dropped by this factor; 0: only the absolute tolerance applies', default='0'),
        'maxIter': no('label', 'Maximum number of iterations', default='1000'), 'minIter': no('label', 'Minimum number of iterations', default='0')}, {}),
    ('linearSolver', 'smoothSolver', 'OpenFOAM/matrices/lduMatrix/solvers/smoothSolver/smoothSolver.C', {'nSweeps': no('label', 'Sweeps between residual evaluations', default='1')}, {}),
    ('functionObject', '.*', 'functionObjects/field/fieldExpression/fieldExpression.C, sampling/probes/probes.C', {'result': known('word', 'Name of the new field, instead of the default'), 'probeLocations': known('pointField', 'The points: ((0 0 0) (1 0 0))', 'm')}, {}),
    ('fvModel|functionObject|fvPatchField', 'coded.*', 'OpenFOAM/db/dynamicLibrary/dynamicCode/dynamicCode.C', {'codeOptions': known('code', 'Compiler options, between #{ and #}: include paths'), 'codeLibs': known('code', 'Linked libraries, between #{ and #}')}, {}),
    # (OpenFOAM 13 runs them without a field and then writes only a warning at every step)
    ('functionObject', 'blendingFactor|components|cylindrical|ddt|div|grad|log|mag|magSqr|randomise|reconstruct|scale|specie(Advective|Diffusive)?Flux|surfaceInterpolate|tr|volField', 'functionObjects/field/fieldExpression/fieldExpression.C', {'field': yes('word', 'Name of the field')}, {}),
    ('zoneGenerator', 'box', 'meshTools/zoneGenerators/volume/box/box.C', {'min': known('point', unit='m'), 'max': {'type': 'point', 'required': 'one of', 'help': 'Maximum corner of the box', 'unit': 'm'}}, {}),
    ('sampledSurface', 'isoSurface', 'sampling/sampledSurface/sampledIsoSurface/sampledIsoSurface.C', {'isoValues': known('scalarList', 'Several values: (0.2 0.5)')}, {}),
    ('absorptionEmissionModel', 'greyMean(Combustion|Reaction)?', 'radiationModels/absorptionEmissionModels/greyMean/greyMean.C', {'<specie>': yes('dictionary', 'One entry for each radiating species: CO2 { Tcommon 200; Tlow 200; Thigh 2500; invTemp true; loTcoeffs (0 0 0 0 0 0); hiTcoeffs (18.741 -121.31e3 273.5e6 -194.05e9 56.31e12 -5.8169e15); }')}, {}),
    ('functionObject', 'setWriteInterval', 'functionObjects/utilities/setWriteInterval/setWriteIntervalFunctionObject.C', {'writeInterval': yes('Function1<scalar>', 'Write interval of the results vs time: a number, or table ((0 0.005) (0.1 0.01))', 's')}, {}),
    ('fvModel', '(constant|Gaussian)bXiIgnition|bXiKernelCorr', 'XiFluid/fvModels/ignition/bXiTimedIgnition/bXiTimedIgnition.C', {n: {'unit': 's'} for n in ('start', 'duration', 'period', 'combustionDuration')}, {}),
    ('fvConstraint', 'fixedValue', 'fvConstraints/fixedValue/fixedValueConstraint.C', {'fieldValues': yes('dictionary', 'The fixed fields and their values, each a constant or a function of time: { U (10 0 0); k 0.375; }')},
        {'example': 'fixedTemperature1\n{\n    type            fixedValue;\n    cellZone        heater;\n    fieldValues\n    {\n        T               350;\n    }\n}\n', 'exampleFrom': 'written from the source'}),
    ('fvPatchField', 'wave(Velocity|Alpha)', 'waves/waveSuperpositions/waveSuperposition/waveSuperposition.C', {}, {'hint': 'The waves themselves are read from constant/waveProperties; the form of a flow with a free surface writes that file (waves).'}),
    ('decompositionMethod', 'metis', 'parallel/decompose/metis (not built with OpenFOAM: lib/dummy/libmetisDecomp.so stands in for it)', {}, {'unsure': True, 'hint': 'OpenFOAM ships only a dummy metis library: it stops with "do not have the metis library loaded" unless the library is built in. scotch does the same job.'}),
    ('decompositionMethod', 'ptscotch', 'parallel/decompose/ptscotch', {}, {'unsure': True, 'hint': 'Only for redistribution in parallel (load balancing): the initial decomposition of a case stops with "Unknown decomposer ptscotch". Use scotch there.'}),
    ('fvMeshTopoChanger', 'refiner', 'fvMeshTopoChangers/refiner/refiner_fvMeshTopoChanger.C (selectRefineCandidates: dict_ itself or each of refinementRegions)', {'field': {'type': 'word', 'help': 'The refinement criterion field, such as alpha.water', 'required': 'one of'},
        'lowerRefineLevel': {'type': 'scalar', 'help': 'Lower refinement limit of the field', 'required': 'one of'}, 'upperRefineLevel': {'type': 'scalar', 'help': 'Upper refinement limit of the field', 'required': 'one of'},
        'maxRefinement': {'type': 'label', 'help': 'Maximum refinement level', 'required': 'one of'}, 'refinementRegions': {'type': 'dictionary', 'help': 'Instead of these four entries: several fields, one dictionary with the same four for each', 'required': 'one of'},
        'refineInterval': {'help': 'Refinement interval in time steps; 0: never'}, 'maxCells': {'help': 'Maximum number of cells'}, 'nBufferLayers': {'help': 'Buffer layers between levels'},
        'correctFluxes': no(None, 'The fluxes corrected on new faces, each with its velocity: ((phi U))')}, {'oneOf': [[['field', 'lowerRefineLevel', 'upperRefineLevel', 'maxRefinement'], ['refinementRegions']]]}),
    ('fvMeshDistributor', 'loadBalancer', 'fvMeshDistributors/loadBalancer/loadBalancer_fvMeshDistributor.C (the method is that of decomposeParDict)', {'method': None}, {}),
    ('functionObject', 'energyFlux|heatFlux|energyAdvectiveFlux', 'functionObjects/field/energyFlux/energyFlux.C (noFieldName_)', {'field': None}, {}),
    ('functionObject', 'sets', 'sampling/sampledSet/sampledSets/sampledSets.C', {'sets': yes('dictionary', 'The lines: ( name { type lineUniform; axis distance; start (0 0 0); end (1 0 0); nPoints 100; } )'), 'fields': yes('wordList', 'The fields: (p U)'),
        'interpolationScheme': yes('word', 'cellPoint: interpolated; cell: cell value'), 'setFormat': yes('model', 'File format: raw is columns of numbers')}, {}),
    ('functionObject', 'surfaces', 'sampling/sampledSurface/sampledSurfaces/sampledSurfaces.C', {'surfaces': yes('dictionary', 'The surfaces: ( name { type cutPlane; ... } )'), 'fields': yes('wordList', 'The fields: (p U)'),
        'interpolationScheme': yes('word', 'cellPoint: interpolated; cell: cell value'), 'surfaceFormat': yes('model', 'File format: vtk opens in ParaView')}, {}),
    ('fvPatchField', 'alphaContactAngle', 'multiphaseModels/multiphaseProperties/alphaContactAngle/alphaContactAngleFvPatchScalarField.C', {'contactAngleProperties': yes('dictionary', 'One dictionary for each of the other fluids: { water { theta0 70; } }; for a velocity-dependent angle also uTheta, thetaA, thetaR'),
        'theta0': None, 'uTheta': None, 'thetaA': None, 'thetaR': None}, {}),
    ('fvPatchField', 'tractionDisplacement', 'solidDisplacement/derivedFvPatchFields/tractionDisplacement/tractionDisplacementFvPatchVectorField.C', {'sigmaD': None, 'traction': {'help': 'Traction on this boundary'}, 'pressure': {'help': 'Pressure on this boundary, positive in compression'}}, {}),
    ('fvPatchField', 'prghUniformTotalPressure', PF + 'derived/totalPressure', {'gamma': when('psi is not none', 'scalar', 'Heat capacity ratio', '-')}, {}),
    ('RAS', 'kineticTheory', 'multiphaseEuler/momentumTransportModels/kineticTheoryModels/viscosityModel/viscosityModel/kineticTheoryViscosityModelNew.C', {'granularViscosityModel': {'type': 'choice', 'options': ['Gidaspow', 'HrenyaSinclair', 'Syamlal', 'none']}}, {}),
    ('fvModel', 'effectivenessHeatExchanger', FM + 'effectivenessHeatExchanger/effectivenessHeatExchanger.C', {'cellZone': ZONE, 'secondaryMassFlowRate': yes('scalar', 'Secondary mass flow rate', 'kg/s'), 'secondaryInletT': yes('scalar', 'Secondary inlet temperature', 'K'),
        'primaryInletT': yes('scalar', 'Primary inlet temperature (meshed side)', 'K'), 'faceZone': yes('word', 'Name of the face zone at the heat exchanger inlet'),
        'effectiveness': yes(None, 'Effectiveness (0 to 1) vs the two mass flow rates: 0.7, or a table { type table; low (0.1 0.1); high (1 1); values (...); }', '-')}, {'checked': True}),
    ('fvModel', 'volumeBlockage', FM + 'volumeBlockage/volumeBlockage.C', {'volumePhase': yes('word', 'Name of the solid phase; the file constant/alpha.<name> holds its volume fraction')}, {'checked': True}),
    ('fvModel', 'solidThermalEquilibrium', FM + 'solidThermalEquilibrium/solidThermalEquilibrium.C', {'solidPhase': yes('word', 'Name of the solid phase; constant/alpha.<name> holds its volume fraction and constant/physicalProperties.<name> its properties'), 'phase': PHASE}, {'checked': True}),
    ('fvModel', 'codedFvModel|coded', FM + 'codedFvModel/codedFvModel.C', {'name': None, 'field': yes('word', 'The field to whose equation the source is added'), 'codeAddSup': no('code', 'C++ for incompressible flow: source[i] -= ...'), 'codeAddRhoSup': no('code', 'C++ for a compressible flow'),
        'codeAddAlphaRhoSup': no('code', 'C++ for multiphase flow')}, {'checked': True}),
    ('functionObject', 'nearWallFields', FO + 'field/nearWallFields/nearWallFields.C', {'fields': yes(None, 'Pairs of a field and a name for its values near the wall: ((U UNear) (p pNear))'), 'patches': yes('patchList', 'The walls'), 'patch': no('patch', 'A single wall, instead of patches'), 'distance': yes('scalar', 'Wall distance', 'm')}, {'checked': True}),
    ('functionObject', 'streamFunction', FO + 'field/streamFunction/streamFunction.C', {'phi': None, 'field': no('word', 'Name of the flux', default='phi'), 'result': no('word', 'Name of the new field', default='streamFunction')}, {'checked': True, 'hint': 'Only for 2D cases.'}),
    ('functionObject', 'turbulenceFields', FO + 'field/turbulenceFields/turbulenceFields.C', {'fields': yes('wordList', 'Fields to write: (k epsilon omega nut nuEff R devTau)'), 'field': no('word', 'A single field, instead of fields'), 'phase': PHASE, 'prefix': no('bool', 'Put "momentumTransport:" before the names', default='no')}, {'checked': True}),
    ('functionObject', 'uniform', FO + 'field/uniform/uniform.C', {'fieldType': yes('word', 'volScalarField, volVectorField ...'), 'field': yes('word', 'Name of the new field'), 'dimensions': yes(None, 'Its dimensions: [0 1 -1 0 0 0 0]'), 'value': yes(None, 'Its value: 1 or (1 0 0)')}, {'checked': True}),
    ('functionObject', 'phaseScalarTransport', FO + 'solvers/phaseScalarTransport/phaseScalarTransport.C', {'field': yes('word', 'Name of the scalar with that of its phase: s.water; its file 0/<field> must be there'), 'diffusivity': yes('choice', 'none, constant (D) or viscosity (alphal and alphat times the viscosity)', options=['none', 'constant', 'viscosity']),
        'D': when('diffusivity is constant', 'scalar', 'Diffusivity', 'm2/s'), 'alphal': when('diffusivity is viscosity', 'scalar', 'Multiplier of the laminar viscosity', '-'), 'alphat': when('diffusivity is viscosity', 'scalar', 'Multiplier of the turbulent viscosity', '-')}, {'checked': True, 'hint': 'For multiphase flow.'}),
    ('functionObject', 'coded', FO + 'utilities/codedFunctionObject/codedFunctionObject.C', {n: h and no('code', h) for n, h in (('name', None), ('codeData', 'C++: data that is kept'), ('codeRead', 'C++ run when the settings are read'), ('codeExecute', 'C++ run at each step'), ('codeWrite', 'C++ run when results are written'),
        ('codeEnd', 'C++ run at the end'), ('codeFields', 'C++: names of the fields it needs'))}, {'checked': True}),
    ('functionObject', '(moving|rigidBody)Forces', FO + 'forces/movingForces, forcesBase.C', {'direction': None, 'cumulative': None, 'nu': None}, {}),
    ('fvPatchField', 'codedFixedValue', PF + 'derived/codedFixedValue/codedFixedValueFvPatchField.C, dynamicCode.C', {'value': yes(None, 'Initial value: uniform 0'), 'code': yes('code', 'C++ that sets the values: operator==(...)'), 'name': {'help': 'Name of the generated library'}},
        {'checked': True}),
    ('fvPatchField', 'codedMixed', PF + 'derived/codedMixed/codedMixedFvPatchField.C, dynamicCode.C', {'refValue': yes(None, 'The value, where valueFraction is 1: uniform 300'), 'refGradient': yes(None, 'The gradient, where valueFraction is 0: uniform 0'), 'valueFraction': yes('field<scalar>', 'Value fraction, 0 to 1: uniform 0.5', '-'),
        'code': yes('code', 'C++ that sets this->refValue(), this->refGrad() and this->valueFraction()'), 'name': {'help': 'Name of the generated library'}}, {'checked': True}),
    ('fvPatchField', 'mixed', PF + 'basic/mixed/mixedFvPatchField.C', {'refValue': yes(None, 'The value, where valueFraction is 1: uniform 300'), 'refGradient': yes(None, 'The gradient, where valueFraction is 0: uniform 0'), 'valueFraction': yes('field<scalar>', 'Value fraction, 0 to 1: uniform 0.5', '-')}, {'checked': True}),
    ('fvPatchField', 'directionMixed', PF + 'basic/directionMixed/directionMixedFvPatchField.C', {'refValue': yes(None, 'The value in the fixed directions'), 'refGradient': yes(None, 'The gradient in the remaining directions'), 'valueFraction': yes('field<symmTensor>', 'Value fraction per direction: uniform (1 0 0 0 0 0) fixes x', '-')}, {'checked': True}),
    ('fvPatchField', 'partialSlip', PF + 'derived/partialSlip/partialSlipFvPatchField.C', {'valueFraction': yes('field<scalar>', '0: free slip, 1: no slip: uniform 0.1', '-')}, {'checked': True}),
    ('fvPatchField', 'plenumPressure', PF + 'derived/plenumPressure/plenumPressureFvPatchScalarField.C', {}, {'checked': True}),
    ('fvPatchField', 'zeroFixedValue', PF + 'derived/zeroFixedValue/zeroFixedValueFvPatchField.C', {'value': None}, {'checked': True}),
    ('fvPatchField', 'convectiveHeatTransfer', 'ThermophysicalTransportModels/fluid/derivedFvPatchFields/convectiveHeatTransfer/convectiveHeatTransferFvPatchScalarField.C', {'L': yes('scalar', 'Wall length in the flow direction', 'm'), 'value': yes(None, 'Value at the start: uniform 0')}, {'checked': True, 'hint': 'For the field alphat, on a wall.'}),
    ('fvPatchField', 'matchedFlowRateOutletVelocity', PF + 'derived/matchedFlowRateOutletVelocity/matchedFlowRateOutletVelocityFvPatchVectorField.C', {'inletPatch': yes('patch', 'The inlet whose flow rate is matched here'), 'volumetric': no('bool', 'yes: the same volume flow; no: the same mass flow', default='yes'), 'rho': no('word', 'With volumetric no: name of the density', default='rho')}, {'checked': True}),
    ('fvPatchField', 'uniformDensityHydrostaticPressure', PF + 'derived/uniformDensityHydrostaticPressure/uniformDensityHydrostaticPressureFvPatchScalarField.C', {'rhoRef': yes('scalar', 'Density of the fluid column', 'kg/m3'), 'pRef': yes('scalar', 'Reference pressure at pRefPoint', 'Pa'),
        'pRefPoint': no('vector', 'Location where the pressure is pRef; if omitted, the reference height hRef', 'm')}, {'checked': True, 'hint': 'Needs gravity (constant/g).'}),
    ('fvPatchField', 'waveInletOutlet', 'waves/derivedFvPatchFields/waveInletOutlet/waveInletOutletFvPatchField.C', {'inletValueAbove': yes('Function1<Type>', 'Inflow value above the wave surface'), 'inletValueBelow': yes('Function1<Type>', 'Inflow value below the wave surface')},
        {'checked': True, 'hint': 'The waves themselves are read from constant/waveProperties.'}),
    ('fvPatchField', 'externalCoupled(Temperature)?', PF + 'derived/externalCoupledMixed/externalCoupledMixedFvPatchField.C', {'commsDir': yes('fileName', 'Exchange folder: "$FOAM_CASE/comms"'), 'file': yes('fileName', 'Name of the file with the values'),
        'initByExternal': yes('bool', 'yes: the external program writes first'), 'waitInterval': no('label', 'Polling interval for the file', 's', '1'), 'timeOut': no('label', 'Timeout', 's', '100 x waitInterval'), 'calcFrequency': no('label', 'Exchange interval in time steps', default='1'), 'log': no('bool', default='no')},
        {'checked': True, 'hint': 'Waits for the files of an external program.'}),
    ('fvPatchField', '(Marshak|grey|wideBand).*Radiation.*', 'radiationModels/derivedFvPatchFields/radiationCoupledBase/radiationCoupledBase.C', {'emissivityMode': {'help': 'lookup: the emissivity specified here; solidRadiation: from the solid on the other side'}, 'emissivity': when('emissivityMode is lookup', 'field<scalar>', 'Emissivity of the wall, 0 to 1: uniform 0.9', '-')}, {}),
    ('linearSolver', 'PCG|PBiCG|PBiCGStab', 'OpenFOAM/matrices/lduMatrix/solvers', {'preconditioner': yes('model', 'DIC for the pressure (symmetric), DILU for the others')}, {}),
    ('linearSolver', 'smoothSolver', 'OpenFOAM/matrices/lduMatrix/solvers/smoothSolver/smoothSolver.C', {'smoother': yes('model', 'symGaussSeidel, GaussSeidel, DILU ...')}, {}),
    # the ways of splitting the mesh: the page gives the number of parts itself
    ('decompositionMethod', '.*', DM + 'decompositionMethod/decompositionMethod.C', {'numberOfSubdomains': None, 'decomposer': None, 'distributor': None, 'method': None,
        'constraints': no('dictionary', 'Decomposition constraints: { cyclics { type preservePatches; patches (inlet outlet); } }')}, {'hint': 'The number of subdomains is the number of cores set on the page.'}),
    ('decompositionMethod', 'simple', DM + 'geometric/geometric.C', {'n': yes(None, 'Subdomains along x, y and z: (2 2 1). Their product must equal the number of cores', within='simpleCoeffs'), 'delta': no('scalar', 'Small rotation of the mesh to avoid ambiguous cell assignment', default='0.001', within='simpleCoeffs')}, {'checked': True}),
    ('decompositionMethod', 'hierarchical', DM + 'hierarchical/hierarchical.C, geometric/geometric.C', {'n': yes(None, 'Subdomains along x, y and z: (2 2 1). Their product must equal the number of cores', within='hierarchicalCoeffs'),
        'order': yes('word', 'The order of decomposition: xyz, zyx ...', within='hierarchicalCoeffs'), 'delta': no('scalar', 'Small rotation of the mesh to avoid ambiguous cell assignment', default='0.001', within='hierarchicalCoeffs')}, {'checked': True}),
    ('decompositionMethod', 'scotch|ptscotch|metis', 'parallel/decompose/scotch/scotch.C, ptscotch.C, metis.C', {n: {'within': '<name>Coeffs'} for n in ('writeGraph', 'strategy', 'options', 'processorWeights')}, {'checked': True}),
    ('decompositionMethod', 'random', DM + 'random/random.C', {'seed': no('label', 'Random seed; if omitted, the system clock', within='randomCoeffs')}, {'checked': True}),
    ('decompositionMethod', 'manual', DM + 'manual/manual.C', {'dataFile': yes('fileName', 'File in constant with the subdomain number of each cell', within='manualCoeffs')}, {'checked': True}),
    ('decompositionMethod', 'structured', DM + 'structured/structured.C', {'patches': yes('patchList', 'The patches the mesh was extruded from', within='structuredCoeffs'), 'method': yes('word', 'Decomposition method of those patches: scotch, simple ...', within='structuredCoeffs')}, {'checked': True}),
    # conditions that belong to the kind of patch: the mesh says so, and the condition must be the same
    ('fvPatchField', 'cyclic|cyclicSlip|empty|symmetry|symmetryPlane|wedge|internal|nonConformalCyclic|nonConformalError', PF + 'constraint, fvPatchField/fvPatchFieldNew.C ("inconsistent patch and patchField types")', {},
        {'checked': True, 'hint': 'Only for a patch of the same type in the mesh, where no other condition is allowed: select the patch type on the form.'}),
    ('fvPatchField', 'processor|processorCyclic|nonConformalProcessorCyclic|calculated|generic', PF + 'constraint, basic/calculated', {}, {'hint': 'Set automatically by OpenFOAM; no selection is required.'}),
    ('fvPatchField', '(fixed|gradient|mixed)Energy|energyJump(AMI)?', 'thermophysicalModels/basic/derivedFvPatchFields', {}, {'hint': 'Set automatically by OpenFOAM for the energy from the temperature condition: specify the condition for T.', 'asText': True}),
]


def apply(cat):
    """The lines above put into a catalogue."""
    for T in cat['tables'].values():                       # (5.0/9.0 is C++, no number that OpenFOAM reads in a file)
        for k in (k for e in T['entries'] for k in e['keywords']):
            m = re.fullmatch(r'([\d.]+) ?/ ?([\d.]+)', str(k.get('default') or ''))
            if m and float(m[2]):
                k['default'] = '%.6g' % (float(m[1]) / float(m[2]))
    for table, name, start, text, source in SCHEMES:
        for e in (cat['tables'].get(table) or {'entries': []})['entries']:
            if re.fullmatch(name, e['name']):
                e.update(argumentsExample=start, argumentsHelp=text, checked=source)
                e.pop('arguments', None)
                if text != NONE:
                    e.pop('noSettings', None)
    for table, name, source, keywords, more in MODELS:
        for t, T in cat['tables'].items():
            if not re.fullmatch(table, t):
                continue
            for e in T['entries']:
                if not re.fullmatch(name, e['name']):
                    continue
                have = {k['name']: k for k in e['keywords']}
                for n, q in keywords.items():
                    q = dict(q, within=q['within'].replace('<name>', e['name'])) if q and 'within' in q else q
                    if q is None:
                        e['keywords'] = [k for k in e['keywords'] if k['name'] != n]
                    elif n in have:
                        have[n].update(q)
                    elif 'required' in q:             # (a line that only says more about a setting makes none)
                        e['keywords'].append(dict({'name': n, 'type': 'entry', 'source': 'hand'}, **q))
                more = dict(more)
                if more.pop('checked', False):
                    e['checked'] = source
                if more.pop('unsure', False):
                    e['unsure'] = True
                e.update(more)
                if e['keywords']:
                    e.pop('noSettings', None)
    return cat
