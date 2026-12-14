import os
import sys
import re
import numpy
import math
import shutil
import subprocess

# NumPy 2.x removed numpy.mat.  KST48 only uses it as a 2-D matrix wrapper.
if not hasattr(numpy, 'mat'):
    numpy.mat = numpy.asmatrix

THRESH_dE = 0.000050
THRESH_RMS = 0.0025
THRESH_MAX_DIS = 0.004
THRESH_MAX_G = 0.0007
THRESH_RMS_G = 0.0005
MAX_STEPS = 100
MAX_STEP_SIZE = 0.1
NUM_ATOM = 0
REDUCED_FACTOR = 0.5
# Optimization algorithm: 'hybrid' (BFGS then GDIIS), 'pure' (BFGS only),
# or 'gdiis' (GDIIS from the very first step).
OPT_METHOD = 'hybrid'
# Scale of the initial identity Hessian.  B0 = scale * I.
INITIAL_HESSIAN_SCALE = 1.0
# Additional scaling of the BFGS quasi-Newton step.  The old tuned hybrid
# path used 15; the corrected pure-BFGS path uses 1 by default.
BFGS_STEP_SCALE = 1.0
LEGACY_BFGS_STEP_SCALE = 15.0
# Updater used for the 3 BFGS pre-steps of the hybrid algorithm.
# 'psb' preserves the tuned legacy behaviour; 'bfgs' uses the corrected update.
HYBRID_PRE_UPDATER = 'psb'
HYBRID_PRE_STEP_SCALE = 1.0
KWD1 = ''
KWD2 = ''
CHARGE1 = 0
CHARGE2 = 0
# TD-DFT excited-state tracking
TRACK_TD = False
TD_ROOT_A = 1
TD_ROOT_B = 1
TD_NSTATES_A = 0
TD_NSTATES_B = 0
TD_TARGET_A = None
TD_TARGET_B = None
TD_MANIFOLD_A = None
TD_MANIFOLD_B = None
TD_TRACK_MODE = 'coefficient'
MULTIWFN_COMM = ''
FORMCHK_COMM = 'formchk'
ORCA2MKL_COMM = 'orca_2mkl'
TD_NTO_TARGET_A = None
TD_NTO_TARGET_B = None
BOHR_TO_ANG = 0.529177210903

LIST_ELEMENT = []
HEADER_A = ''
HEADER_B = ''
TAIL1 = ''
TAIL2 = ''
CONSTRAINTS = []
SCANS = []
GEOM = []
LST1 = []
LST2 = []

# constraints = [['R',1,2,1.0]]
# constraints = [['A',2,1,3,90],['R',1,2,1.2],['R',1,3,1.2]]
PROG = 'gaussian'
PROG_COMM = 'g16'
METHOD = ''
TD1 = ''
TD2 = ''
MP2 = False
DELETE_GBW = False

LAMBDAS = []
BAGELMODEL = ''

FIX_DE = 0
LAMBDA_DE = []

def buildHeader(
        NProcs,
        Mem,
        Charge1,
        Charge2,
        Mult1,
        Mult2,
        Method,
        Prog,
        Td1='',
        Td2=''):
    header_1, header_2 = ['', '']
    if ISONIOM:
        header_1 = f'%chk=a.chk\n%nprocshared={NProcs} \n%mem={Mem} \n# {Method} {Td1} nosymm\n\n Title Card \n\n{CHARGEANDMULTFORONIOM1}'
        header_2 = f'%chk=b.chk\n%nprocshared={NProcs} \n%mem={Mem} \n# {Method} {Td2} nosymm\n\n Title Card \n\n{CHARGEANDMULTFORONIOM2}'
    elif Prog == 'gaussian':
        header_1 = f'%chk=a.chk\n%nprocshared={NProcs} \n%mem={Mem} \n# {Method} {Td1} nosymm\n\n Title Card \n\n{Charge1} {Mult1}'
        header_2 = f'%chk=b.chk\n%nprocshared={NProcs} \n%mem={Mem} \n# {Method} {Td2} nosymm\n\n Title Card \n\n{Charge2} {Mult2}'
    elif Prog == 'orca':
        header_1 = f'%pal nprocs {NProcs} end\n%maxcore {Mem} \n! {Method} \n\n *xyz {Charge1} {Mult1}'
        header_2 = f'%pal nprocs {NProcs} end\n%maxcore {Mem} \n! {Method} \n\n *xyz {Charge2} {Mult2}'
        if '***' in header_1:
            header_1 = header_1.replace('***', 'JOBS/a.gbw')
        if '***' in header_2:
            header_2 = header_2.replace('***', 'JOBS/b.gbw')
    return [header_1, header_2]


def buildInitJob(
        NProcs,
        Mem,
        Charge1,
        Charge2,
        Mult1,
        Mult2,
        Method,
        Prog,
        RunMode,
        Td1='',
        Td2=''):
    header_1, header_2 = ['', '']
    if RunMode == 'normal' or RunMode == 'read' or RunMode == 'noread':
        header_1, header_2 = buildHeader(
            NProcs, Mem, Charge1, Charge2, Mult1, Mult2, Method, Prog, Td1=Td1, Td2=Td2)
    elif RunMode == 'stable' or RunMode == 'inter_read':
        if Prog == 'gaussian':
            header_1, header_2 = buildHeader(
                NProcs, Mem, Charge1, Charge2, Mult1, Mult2, Method + ' stable=opt', Prog)
        elif Prog == 'orca':
            header_1, header_2 = buildHeader(NProcs, Mem, Charge1, Charge2, Mult1, Mult2, Method +
                                             '\n %scf stabperform true StabRestartUHFifUnstable true end \n', Prog)
        else:
            raise Exception('This PROGram not supported for STABLE mode!')
    else:
        raise Exception('Unknown mode!')
    if '"***"' in header_1:
        header_1 = header_1.replace('"***"', f'"JOBS/a.gbw"')
    if '"***"' in header_2:
        header_1 = header_2.replace('"***"', f'"JOBS/b.gbw"')
    return [header_1, header_2]


def runPrePoint(Header_1, Header_2, Prog, RunMode='normal'):
    # os.system('cp *.chk JOBS; cp *.gbw JOBS')
    if Prog == 'gaussian':
        writeGjf(GEOM, Header_1, TAIL1, f'JOBS/pre_A.gjf')
        writeGjf(GEOM, Header_2, TAIL2, f'JOBS/pre_B.gjf')
        os.system(f'{PROG_COMM} JOBS/pre_B.gjf')
        if RunMode == 'inter_read':
            os.system(f'cp b.chk a.chk')
            os.system(f'sed -i "s/#/# guess=(read,mix)/g" JOBS/pre_A.gjf')
        os.system(f'{PROG_COMM} JOBS/pre_A.gjf')

    elif Prog == 'orca':
        writeORCA(GEOM, Header_1, TAIL1, f'JOBS/pre_A.inp')
        writeORCA(GEOM, Header_2, TAIL2, f'JOBS/pre_B.inp')
        os.system(f'{PROG_COMM} JOBS/pre_B.inp > JOBS/pre_B.out')
        os.system(f'cp JOBS/pre_B.gbw JOBS/b.gbw')
        if RunMode == 'inter_read':
            os.system(f'cp JOBS/pre_B.gbw JOBS/a.gbw')
            print(
                'Note: The inter_read mode is set for ORCA. In Gaussian, the PROGram automatically add guess=mix for state A, \
but this will not be done for ORCA. If you want to converge to correct OSS wavefunction from a triplet wavefunction, guess=(read,mix) \
is always beneficial. So please do not forget to add relevant convergence controlling in your ORCA tail part.')
        os.system(f'{PROG_COMM} JOBS/pre_A.inp > JOBS/pre_A.out')
        os.system(f'cp JOBS/pre_A.gbw JOBS/a.gbw')

    # elif PROG == 'xtb':
    #   writeXYZ(geom, f'JOBS/pre_A.xyz')
    #   writeXYZ(geom, f'JOBS/pre_B.xyz')
    #   os.system(f'{prog_comm} JOBS/pre.xyz --engrad')
    #   os.system(f'{prog_comm} JOBS/pre.xyz --engrad')
def geom2Json(Elements, Geom):
    result = '"geometry" : [\n'
    Geom = numpy.mat(Geom)
    for i in range(NUM_ATOM):
        result += ''.join([
            '{ "atom" : ', \
            f'"{Elements[i]}",' \
            f'"xyz" : [ {Geom[0, i*3]}, {Geom[0, i*3 + 1]}, {Geom[0, i*3 + 2]} ]' \
             '}'])
        if i != NUM_ATOM - 1:
            result += ','
        result += '\n'
    result += ']\n'
    return result


def inputParser(Path):
    global GEOM
    global LST2
    global LST1
    global LIST_ELEMENT
    global NUM_ATOM
    global PROG
    global TD1
    global TD2
    global MP2
    global PROG_COMM
    global TAIL1
    global TAIL2
    global REDUCED_FACTOR
    global MAX_STEPS
    global MAX_STEP_SIZE
    global THRESH_dE
    global THRESH_RMS
    global THRESH_MAX_DIS
    global THRESH_MAX_G
    global THRESH_RMS_G
    global BAGELMODEL
    global ISONIOM
    global CHARGEANDMULTFORONIOM1
    global CHARGEANDMULTFORONIOM2
    global ONIOMLAYERINFO
    global FIXEDATOMS
    global FIX_DE
    global OPT_METHOD
    global INITIAL_HESSIAN_SCALE
    global BFGS_STEP_SCALE
    global HYBRID_PRE_UPDATER
    global HYBRID_PRE_STEP_SCALE
    global KWD1
    global KWD2
    global CHARGE1
    global CHARGE2
    global TRACK_TD
    global TD_TRACK_MODE
    global MULTIWFN_COMM
    global FORMCHK_COMM
    global ORCA2MKL_COMM
    charge, mult1, mult2, method, nprocs, mem, state1, state2, charge2 = ['', '', '', '', '', '', '', '', '']
    command = {'gau': '', 'orca': '', 'xtb': '', 'bagel': ''}
    runMode = 'normal'
    ISONIOM = False
    FIXEDATOMS = []
    with open(Path) as f:
        isGEOM = False
        isLST1 = False
        isLST2 = False
        isTAIL1 = False
        isTAIL2 = False
        isConst = False
        for l in f:
            l_bk = l
            l = l.lower().strip()
            if '#' in l:
                l = l.split('#')[0]
            elif '*geom' in l:
                isGEOM = True
                LIST_ELEMENT = []
                GEOM = []
                ONIOMLAYERINFO = []
            if '*lst1' in l:
                isLST1 = True
            if '*lst1' in l:
                isLST2 = True
            elif l == '*' and isGEOM:
                isGEOM = False
            elif l == '*' and isLST1:
                isLST1 = False
            elif l == '*' and isLST2:
                isLST2 = False
            elif '*tail1' in l:
                isTAIL1 = True
            elif '*tail2' in l:
                isTAIL2 = True
            elif l == '*' and isTAIL2:
                isTAIL2 = False
            elif l == '*' and isTAIL1:
                isTAIL1 = False
            elif '*constr' in l:
                isConst = True
            elif l == '*' and isConst:
                isConst = False
            elif isGEOM and (re.match("\\s*\\S+\\s+\\-*[0-9]+", l)):
                l_splitted = l.split()
                GEOM.extend(l_splitted[1:4])
                LIST_ELEMENT.append(l_splitted[0])
                NUM_ATOM += 1
                if len(l_splitted) > 4:
                    ONIOMLAYERINFO.append(' '.join(l_splitted[4:]))
            elif isGEOM and '@' in l: #2023 Oct: reading geometry from a Gaussian output file
                geomArr, elementArr = externalGeomReader(l_bk.strip().split('@')[1])
                GEOM = geomArr[:]
                LIST_ELEMENT = elementArr[:]
                NUM_ATOM = len(LIST_ELEMENT)
            elif isLST1 and (re.match("\\s*\\S+\\s+\\-*[0-9]+", l)):
                LST1.extend([ float(i) for i in l.split()[1:] ])
                LIST_ELEMENT.append(l.split()[0])
                NUM_ATOM += 1
            elif isLST2 and (re.match("\\s*\\S+\\s+\\-*[0-9]+", l)):
                LST2.extend([ float(i) for i in l.split()[1:] ])
            elif isTAIL1:
                TAIL1 += l
                TAIL1 += '\n'
            elif isTAIL2:
                TAIL2 += l
                TAIL2 += '\n'
            elif isConst and l != '':
                l_splitted = l.split()
                if (l_splitted[0] != 's'):
                    CONSTRAINTS.append(l.split())
                else:
                    if l_splitted[1] == 'r':
                        SCANS.append([l_splitted[1:4], l_splitted[4:]])
                    elif l_splitted[1] == 'a':
                        SCANS.append([l_splitted[1:5], l_splitted[5:]])
            if '=' in l and not isTAIL1 and not isTAIL2:
                parameter = '='.join(l.split('=')[1:]).strip()
                parameter_bk = '='.join(l_bk.split('=')[1:]).strip()
                if 'mem' in l:
                    mem = parameter
                elif 'nprocs' in l:
                    nprocs = parameter
                elif 'isoniom' in l and parameter == 'true':
                    ISONIOM = True
                elif 'chargeandmultforoniom1' in l:
                    CHARGEANDMULTFORONIOM1 = parameter
                elif 'chargeandmultforoniom2' in l:
                    CHARGEANDMULTFORONIOM2 = parameter
                elif 'charge2' in l:
                    charge2 = parameter
                elif 'charge' in l:
                    charge = parameter
                elif 'opt_method' in l:
                    OPT_METHOD = parameter.lower()
                elif 'initial_hessian_scale' in l:
                    INITIAL_HESSIAN_SCALE = float(parameter)
                elif 'bfgs_step_scale' in l:
                    BFGS_STEP_SCALE = float(parameter)
                elif 'track_td' in l and parameter == 'true':
                    TRACK_TD = True
                elif 'td_track_mode' in l:
                    TD_TRACK_MODE = parameter.lower()
                elif 'multiwfn_comm' in l:
                    MULTIWFN_COMM = parameter_bk.strip()
                elif 'formchk_comm' in l:
                    FORMCHK_COMM = parameter_bk.strip()
                elif 'orca2mkl_comm' in l:
                    ORCA2MKL_COMM = parameter_bk.strip()
                elif 'hybrid_pre_updater' in l:
                    HYBRID_PRE_UPDATER = parameter.lower()
                elif 'hybrid_pre_step_scale' in l:
                    HYBRID_PRE_STEP_SCALE = float(parameter)
                elif 'method' in l:
                    method = parameter
                elif 'mult1' in l:
                    mult1 = int(parameter)
                elif 'mult2' in l:
                    mult2 = int(parameter)
                elif 'state1' in l:
                    state1 = int(parameter)
                elif 'state2' in l:
                    state2 = int(parameter)
                elif 'de_thresh' in l:
                    THRESH_dE = float(parameter)
                elif 'rms_thresh' in l:
                    THRESH_RMS = float(parameter)
                elif 'max_dis_thresh' in l:
                    THRESH_MAX_DIS = float(parameter)
                elif 'max_g_thresh' in l:
                    THRESH_MAX_G = float(parameter)
                elif 'rms_g_thresh' in l:
                    THRESH_RMS_G = float(parameter)
                elif 'max_steps' in l:
                    MAX_STEPS = float(parameter)
                elif 'max_step_size' in l:
                    MAX_STEP_SIZE = float(parameter)
                elif 'program' in l:
                    PROG = parameter
                elif 'gau_comm' in l:
                    command['gaussian'] = parameter_bk
                elif 'orca_comm' in l:
                    command['orca'] = parameter_bk
                elif 'xtb_comm' in l:
                    command['xtb'] = parameter_bk
                elif 'bagel_comm' in l:
                    command['bagel'] = parameter_bk
                elif 'td1' in l:
                    TD1 = parameter
                elif 'td2' in l:
                    TD2 = parameter
                elif 'kwd1' in l:
                    KWD1 = parameter_bk.strip()
                elif 'kwd2' in l:
                    KWD2 = parameter_bk.strip()
                elif 'mp2' in l and parameter == 'true':
                    MP2 = True
                elif 'reduced_factor' in l:
                    REDUCED_FACTOR = float(parameter)
                elif 'bagel_model' in l:
                    BAGELMODEL = parameter
                elif 'mode' in l:
                    runMode = parameter
                elif 'fixedatoms' in l:
                    for atomGroup in parameter.split(','):
                        if '-' in atomGroup:
                            for i in range(int(atomGroup.split('-')[0]) - 1, int(atomGroup.split('-')[1])):
                                FIXEDATOMS.append(i)
                        else:
                            FIXEDATOMS.append(int(atomGroup) - 1)
                elif 'fix_de' in l:
                    FIX_DE = float(parameter)
    GEOM = numpy.mat(GEOM)
    LST1 = numpy.mat(LST1)
    LST2 = numpy.mat(LST2)
    PROG_COMM = command[PROG]
    if charge2 == '':
        charge2 = charge
    CHARGE1 = int(charge) if str(charge).strip() != '' else 0
    CHARGE2 = int(charge2) if str(charge2).strip() != '' else CHARGE1
    if PROG == 'bagel' and BAGELMODEL:
        print(f'You are using the BAGEL model using file {BAGELMODEL}. '
              'Please ensure it is correct.')
    return [nprocs, mem, charge, charge2, mult1, mult2, method, runMode, state1, state2]


def modifyMETHOD(Prog, Method, RunMode):
    if Prog == 'gaussian':
        Method += ' force '
    elif Prog == 'orca':
        Method += ' engrad '
    # if noread mode is set, do not read the initial wavefunctions
    if RunMode != 'noread':
        if Prog == 'gaussian':
            Method += ' guess=read '
        elif Prog == 'orca':
            Method += '\n!moread \n %moinp "***"\n'
    return Method


def readForceAndGeomForGaussian(path):
    forceArr = []
    geomArr = []
    with open(path) as f:
        isForce = False
        isGeom = False
        E = 0
        archivePart = ''
        #isArchive = False
        for l in f.readlines():
            if 'Input orientation' in l:
                isGeom = True
                geomArr = []
            elif 'Distance matrix' in l or 'Rotational constants' in l:
                isGeom = False
            elif 'Forces (Hartrees/Bohr)' in l:
                isForce = True
            elif 'Cartesian Forces:  Max' in l:
                isForce = False
            elif 'SCF DONE' in l.upper():
                E = float(l.split('=')[1].upper().split('A.U.')[0])
            elif 'extrapolated energy' in l.lower():
                E = float(l.split('=')[1])
            elif 'E(TD-HF/TD-DFT)' in l.upper():
                E = float(l.split('=')[1])
            elif MP2 and '\\' in l.upper():
            #elif MP2 and 'MP2=' in l.upper():  # read the MP2 energy in the archive part of a log file
                archivePart += l.upper().strip()
                #isArchive = True
            #elif isArchive:
                # sometimes the MP2 energy may be separated by a \n. Two lines
                # have to be combined
                #archivePart += l.upper().strip()
                #isArchive = False
                #E = float(archivePart.split('MP2=')[1].split('=')[0])
            elif isForce and (re.match("\\s*[0-9]+\\s+[0-9]+\\s*\\-*[0-9]+", l) is not None):
                forceArr.extend(l.split()[2:])
            elif isGeom and (re.match("\\s*[0-9]+\\s+[0-9]+\\s*[0-9]+\\s*\\-*[0-9]+", l) is not None):
                geomArr.extend(l.split()[3:])
    if MP2:
        E = float(archivePart.split('MP2=')[1].split('\\')[0])
    geomArr = [float(i) for i in geomArr]
    # forceArr = [float(i)/0.529 for i in forceArr]
    forceArr = [float(i) for i in forceArr]
    return [geomArr, forceArr, E]


def readForceAndGeomForORCA(path):
    forceArr = []
    geomArr = []
    splittedPath = path.split('.')
    # replace A.xxx into A.engrad
    path = ''.join(splittedPath[:-1]) + '.engrad'
    with open(path) as f:
        isForce = False
        isGeom = False
        isEnergy = False
        E = 0
        for l in f.readlines():
            if 'The atomic numbers and current coordinates in Bohr' in l:
                isGeom = True
                geomArr = []
            elif '#' in l and len(geomArr) > 3:
                isGeom = False
            elif 'The current gradient' in l:
                isForce = True
            elif '#' in l and len(forceArr) > 3:
                isForce = False
            elif 'current total energy in Eh' in l:
                isEnergy = True
            elif '#' in l and E != 0:
                isEnergy = False
            elif isEnergy and (re.match("\\s*\\-*[0-9]+", l) is not None):
                E = float(l.strip())
            elif isForce and (re.match("\\s*\\-*[0-9]+", l) is not None):
                forceArr.append(l.strip())
            elif isGeom and (re.match("\\s*[0-9]+\\s*\\-*[0-9]+", l) is not None):
                geomArr.extend(l.split()[1:])
    path = ''.join(splittedPath[:-1]) + '.log'
    with open(path) as f:
    #the engrad file does not contain right TD-DFT energy for ORCA. Read it from .log
        for l in f.readlines():
            #if 'E(tot)' in l:
            #    E = float(l.split('=')[1].strip().split()[0])
            if 'FINAL SINGLE POINT ENERGY' in l:
                E = float(l.split()[-1])
    geomArr = [float(i) * 0.52918 for i in geomArr]  # change Bohr to angstrom
    # ORCA outputs gradients. Here it is adapted to gaussian, which is the
    # force
    forceArr = [-float(i) for i in forceArr]
    return [geomArr, forceArr, E]

def readForceAndGeomForBAGEL(path, state):
    forceArr = []
    geomArr = []
    E = 0
    with open(path) as f:
        isForce = False
        isGeom = False
        isEnergy = False
        E = 0
        for l in f.readlines():
            if '*** Geometry ***' in l:
                isGeom = True
                geomArr = []
            elif 'Number of auxiliary basis functions' in l:
                isGeom = False
            elif 'Nuclear energy gradient' in l:
                isForce = True
            elif '* Gradient computed with' in l:
                isForce = False
            elif ' === FCI iteration ===' in l:
                isEnergy = True
            elif isEnergy and (re.match(r"\s*[0-9]+\s*[0-9]+\s*\*\s*\-*[0-9]+", l) is not None):
                if int(l.split()[1]) == int(state):
                    E = float(l.split()[-3])
            elif 'MS-CASPT2 energy : state' in l:
                if int(l.split('state')[1].split()[0]) == int(state):
                    E = float(l.split('state')[1].split()[1])
            elif isGeom and '{ "atom" :' in l:
                #{ "atom" : "C", "xyz" : [      7.990821,      1.210697,      3.574653 ] },
                thisAtom = l.split('[')[-1].split(']')[0].split(',')
                geomArr.extend(thisAtom)
            elif isForce and (re.match(r"\s*[x,y,z]\s*\-*[0-9]+", l) is not None):
                forceArr.append(l.split()[-1])
    # BAGEL outputs gradients. Here it is adapted to gaussian, which is the
    # force
    geomArr = [float(i) * 0.52918 for i in geomArr]  # change Bohr to angstrom
    forceArr = [-float(i) for i in forceArr]
    #print(f'Now reading energy for the state {state}, it is {E}')
    return [geomArr, forceArr, E]

def readForceAndGeom(path, state = 0):
    forceArr = []
    geomArr = []
    E = 0
    if PROG == 'gaussian':
        geomArr, forceArr, E = readForceAndGeomForGaussian(path)
    elif PROG == 'orca':
        geomArr, forceArr, E = readForceAndGeomForORCA(path)
    elif PROG == 'xtb':
        # xTB --grad writes an ORCA-style .engrad file next to the input.
        geomArr, forceArr, E = readForceAndGeomForORCA(path)
    elif PROG == 'bagel':
        geomArr, forceArr, E= readForceAndGeomForBAGEL(path, state)
    else:
        raise Exception('Unsupported program!')
    for i in FIXEDATOMS:
        forceArr[i * 3 + 0] = 0
        forceArr[i * 3 + 1] = 0
        forceArr[i * 3 + 2] = 0
    return [geomArr, forceArr, E]

def readGeomFromXyz(path):
    geomArr = []
    tempElementArr = []
    with open(path) as f:
        for l in f.readlines():
            if re.match(r"\s*\S+\s+\-*[0-9]*\.*[0-9]+\s+\-*[0-9]*\.*[0-9]+\s+\-*[0-9]*\.*[0-9]+\s*", l) is not None:
                geomArr.extend(l.split()[1:])
                tempElementArr.append(l.split()[0])
            elif l.strip().isdigit(): # update the geometry and elements for xyz trajectories
                geomArr = []
                tempElementArr = []
    geomArr = [float(i) for i in geomArr]
    return [geomArr, tempElementArr]

def readGeomFromGjf(path):
    geomArr = []
    tempElementArr = []
    with open(path) as f:
        for l in f.readlines():
            if re.match(r"\s*\S+\s+\-*[0-9]*\.*[0-9]+\s+\-*[0-9]*\.*[0-9]+\s+\-*[0-9]*\.*[0-9]+\s*", l) is not None:
                geomArr.extend(l.split()[1:])
                tempElementArr.append(l.split()[0])
    geomArr = [float(i) for i in geomArr]
    return [geomArr, tempElementArr]

def readGeomFromLog(path):
    geomArr = []
    tempElementArr = []
    with open(path) as f:
        isForce = False
        isGeom = False
        E = 0
        archivePart = ''
        isArchive = False
        for l in f.readlines():
            if 'Input orientation' in l:
                isGeom = True
                geomArr = []
                tempElementArr = []
            elif 'Distance matrix' in l or 'Rotational constants' in l:
                isGeom = False
            elif isGeom and (re.match("\\s*[0-9]+\\s+[0-9]+\\s*[0-9]+\\s*\\-*[0-9]+", l) is not None):
                geomArr.extend(l.split()[3:])
                tempElementArr.append(l.split()[1])
    geomArr = [float(i) for i in geomArr]
    return [geomArr, tempElementArr]

def externalGeomReader(path):
    if '.log' in path:
        return readGeomFromLog(path)
    elif '.xyz' in path:
        return readGeomFromXyz(path)
    elif '.gjf' in path:
        return readGeomFromGjf(path)
    else:
        raise Exception('Unsupported external geometry file!')

# read constraints and add it to the gradients according to a harmonic term; which is deprecated because of the slow convergence
# constr list:[['r', 1 , 2, 1.5], ['a', 1, 2, 3]], starting from 1
def addConst(geomArr, forceArr, constrList):
    constrR = []
    constrA = []
    constrD = []
    newForce = forceArr[:]
    applyForce = 10
    for i in constrList:
        if i[-1] == -1:  # skip invalid constrain. This feature is used in the PES-scan part
            continue
        if i[0] == 'r':
            constrR.append([int(i[1]) - 1, int(i[2]) - 1, float(i[3])])
        if i[0] == 'a':
            constrA.append([int(i[1]) - 1, int(i[2]) - 1, int(i[3]) - 1, math.cos(float(i[4]) / 180.0 * math.pi)])
    for i in constrR:  # [atom_a, atom_b, dist]
        x1, y1, z1 = geomArr[i[0] * 3: i[0] * 3 + 3]
        x2, y2, z2 = geomArr[i[1] * 3: i[1] * 3 + 3]
        r12 = math.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2 + (z2 - z1) ** 2)
        newForce[i[0] * 3 + 0] += applyForce * (x1 - x2) * (1 - i[2] / r12)
        newForce[i[0] * 3 + 1] += applyForce * (y1 - y2) * (1 - i[2] / r12)
        newForce[i[0] * 3 + 2] += applyForce * (z1 - z2) * (1 - i[2] / r12)
        newForce[i[1] * 3 + 0] -= applyForce * (x1 - x2) * (1 - i[2] / r12)
        newForce[i[1] * 3 + 1] -= applyForce * (y1 - y2) * (1 - i[2] / r12)
        newForce[i[1] * 3 + 2] -= applyForce * (z1 - z2) * (1 - i[2] / r12)
    for i in constrA:
        # constraint for angle ABC: lambda * ((BA dot BC)/|BA||BC| - cosAngle)^2
        # its deriv: lambda * (cos_current - target) * d(cos)
        xA, yA, zA = geomArr[i[0] * 3: i[0] * 3 + 3]
        xB, yB, zB = geomArr[i[1] * 3: i[1] * 3 + 3]
        xC, yC, zC = geomArr[i[2] * 3: i[2] * 3 + 3]
        rBA = math.sqrt((xA - xB) ** 2 + (yA - yB) ** 2 + (zA - zB) ** 2)
        rBC = math.sqrt((xC - xB) ** 2 + (yC - yB) ** 2 + (zC - zB) ** 2)
        BAdotBC = (xA - xB) * (xC - xB) + (yA - yB) * (yC - yB) + (zA - zB) * (zC - zB)
        cosAngle_current = BAdotBC / rBA / rBC
        cosTarget = i[3]
        dCos_dxA = (rBA * (xC - xB) - BAdotBC * (xA - xB)) / (rBC * rBA ** 2)
        dCos_dxC = (rBC * (xA - xB) - BAdotBC * (xC - xB)) / (rBA * rBC ** 2)
        dCos_dyA = (rBA * (yC - yB) - BAdotBC * (yA - yB)) / (rBC * rBA ** 2)
        dCos_dyC = (rBC * (yA - yB) - BAdotBC * (yC - yB)) / (rBA * rBC ** 2)
        dCos_dzA = (rBA * (zC - zB) - BAdotBC * (zA - zB)) / (rBC * rBA ** 2)
        dCos_dzC = (rBC * (zA - zB) - BAdotBC * (zC - zB)) / (rBA * rBC ** 2)
        dCos_dxB = (rBA * rBC * (2 * xB - xA - xC) + BAdotBC * xB * (rBA ** 2 + rBC ** 2) / rBA / rBC) / (
                    rBC ** 2 * rBA ** 2)
        dCos_dyB = (rBA * rBC * (2 * yB - yA - yC) + BAdotBC * yB * (rBA ** 2 + rBC ** 2) / rBA / rBC) / (
                    rBC ** 2 * rBA ** 2)
        dCos_dzB = (rBA * rBC * (2 * zB - zA - zC) + BAdotBC * zB * (rBA ** 2 + rBC ** 2) / rBA / rBC) / (
                    rBC ** 2 * rBA ** 2)
        newForce[i[0] * 3 + 0] += applyForce * (cosAngle_current - cosTarget) * dCos_dxA
        newForce[i[0] * 3 + 1] += applyForce * (cosAngle_current - cosTarget) * dCos_dyA
        newForce[i[0] * 3 + 2] += applyForce * (cosAngle_current - cosTarget) * dCos_dzA
        newForce[i[1] * 3 + 0] += applyForce * (cosAngle_current - cosTarget) * dCos_dxB
        newForce[i[1] * 3 + 1] += applyForce * (cosAngle_current - cosTarget) * dCos_dyB
        newForce[i[1] * 3 + 2] += applyForce * (cosAngle_current - cosTarget) * dCos_dzB
        newForce[i[2] * 3 + 0] += applyForce * (cosAngle_current - cosTarget) * dCos_dxC
        newForce[i[2] * 3 + 1] += applyForce * (cosAngle_current - cosTarget) * dCos_dyC
        newForce[i[2] * 3 + 2] += applyForce * (cosAngle_current - cosTarget) * dCos_dzC
    return newForce


# add constraints with the Lagrange method
# constr list:[['r', 1 , 2, 1.5], ['a', 1, 2, 3]], starting from 1
def addConstLag(geomArr, forceArr, constrList):
    global LAMBDAS
    constrR = []
    constrA = []
    constrD = []
    constrE = []
    newForce = forceArr[:]
    applyForce = 10
    for i in constrList:
        if i[-1] == -1:  # skip invalid constrain. This feature is used in the PES-scan part
            continue
        if i[0] == 'r':
            constrR.append([int(i[1]) - 1, int(i[2]) - 1, float(i[3])])
        if i[0] == 'a':
            constrA.append([int(i[1]) - 1, int(i[2]) - 1, int(i[3]) - 1, math.cos(float(i[4]) / 180.0 * math.pi)])
    totalConst = len(constrR) + len(constrA) + len(constrE)
    if totalConst == 0:
        return newForce
    index = 0
    dL_dlambda = []
    dCondition_dR = numpy.zeros(shape=(totalConst, NUM_ATOM * 3))
    for j in range(len(constrR)):  # [atom_a, atom_b, dist]
        i = constrR[index]
        x1, y1, z1 = geomArr[i[0] * 3: i[0] * 3 + 3]
        x2, y2, z2 = geomArr[i[1] * 3: i[1] * 3 + 3]
        r12 = math.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2 + (z2 - z1) ** 2)
        dCondition_dR[index, i[0] * 3 + 0] = + (x1 - x2) / r12
        dCondition_dR[index, i[0] * 3 + 1] = + (y1 - y2) / r12
        dCondition_dR[index, i[0] * 3 + 2] = + (z1 - z2) / r12
        dCondition_dR[index, i[1] * 3 + 0] = - (x1 - x2) / r12
        dCondition_dR[index, i[1] * 3 + 1] = - (y1 - y2) / r12
        dCondition_dR[index, i[1] * 3 + 2] = - (z1 - z2) / r12
        dL_dlambda.append(r12 - i[2])
        index += 1
    for j in range(len(constrA)):
        i = constrA[index]
        # constraint for angle ABC: lambda * ((BA dot BC)/|BA||BC| - cosAngle)^2
        # its deriv: lambda * (cos_current - target) * d(cos)
        xA, yA, zA = geomArr[i[0] * 3: i[0] * 3 + 3]
        xB, yB, zB = geomArr[i[1] * 3: i[1] * 3 + 3]
        xC, yC, zC = geomArr[i[2] * 3: i[2] * 3 + 3]
        rBA = math.sqrt((xA - xB) ** 2 + (yA - yB) ** 2 + (zA - zB) ** 2)
        rBC = math.sqrt((xC - xB) ** 2 + (yC - yB) ** 2 + (zC - zB) ** 2)
        BAdotBC = (xA - xB) * (xC - xB) + (yA - yB) * (yC - yB) + (zA - zB) * (zC - zB)
        cosAngle_current = BAdotBC / rBA / rBC
        cosTarget = i[3]
        dCos_dxA = (rBA * (xC - xB) - BAdotBC * (xA - xB)) / (rBC * rBA ** 2)
        dCos_dxC = (rBC * (xA - xB) - BAdotBC * (xC - xB)) / (rBA * rBC ** 2)
        dCos_dyA = (rBA * (yC - yB) - BAdotBC * (yA - yB)) / (rBC * rBA ** 2)
        dCos_dyC = (rBC * (yA - yB) - BAdotBC * (yC - yB)) / (rBA * rBC ** 2)
        dCos_dzA = (rBA * (zC - zB) - BAdotBC * (zA - zB)) / (rBC * rBA ** 2)
        dCos_dzC = (rBC * (zA - zB) - BAdotBC * (zC - zB)) / (rBA * rBC ** 2)
        dCos_dxB = (rBA * rBC * (2 * xB - xA - xC) + BAdotBC * xB * (rBA ** 2 + rBC ** 2) / rBA / rBC) / (
                    rBC ** 2 * rBA ** 2)
        dCos_dyB = (rBA * rBC * (2 * yB - yA - yC) + BAdotBC * yB * (rBA ** 2 + rBC ** 2) / rBA / rBC) / (
                    rBC ** 2 * rBA ** 2)
        dCos_dzB = (rBA * rBC * (2 * zB - zA - zC) + BAdotBC * zB * (rBA ** 2 + rBC ** 2) / rBA / rBC) / (
                    rBC ** 2 * rBA ** 2)
        dCondition_dR[index, i[0] * 3 + 0] = dCos_dxA
        dCondition_dR[index, i[0] * 3 + 1] = dCos_dyA
        dCondition_dR[index, i[0] * 3 + 2] = dCos_dzA
        dCondition_dR[index, i[1] * 3 + 0] = dCos_dxB
        dCondition_dR[index, i[1] * 3 + 1] = dCos_dyB
        dCondition_dR[index, i[1] * 3 + 2] = dCos_dzB
        dCondition_dR[index, i[2] * 3 + 0] = dCos_dxC
        dCondition_dR[index, i[2] * 3 + 1] = dCos_dyC
        dCondition_dR[index, i[2] * 3 + 2] = dCos_dzC
        dL_dlambda.append(cosAngle_current - cosTarget)
        index += 1
    #if len(constrE) > 1:
    #    raise Exception("More than one dE constraints are employed. Which one should I follow?")
    #elif len(constrE) == 1:
    #    if forceArr1 == None or forceArr2 == None:
    #        raise Exception("Fix-dE opt is set but forces are not delivered correctly.")
    #    dE_target = constrE[0][0]
    #    dL_dlambda.append(E1 - E2 - dE_target)
    #    for i in range(len(forceArr)):
    #        dCondition_dR[index, i] = forceArr1[i] - forceArr2 [i]
    if LAMBDAS == []:  # now generate lambda = C_T*G/(C.T*C), G=original gradient, C=dConstraint/dx
        LAMBDAS = [(-float(dCondition_dR[i, :] * numpy.mat(forceArr).T) \
                    / numpy.dot(dCondition_dR[0, :], dCondition_dR[0, :].T)) \
                   * (len(constrR) + len(constrA)) for i in range(totalConst)]
    # LAMBDAS = [0.5] * totalConst
    print(f'The current multipliers for geometry constraints are {LAMBDAS}')
    dCondition_dR = numpy.mat(LAMBDAS) * dCondition_dR
    for i in range(len(newForce)):
        for j in range(totalConst):
            newForce[i] += dCondition_dR[j, i]
    newForce.extend(dL_dlambda)
    return newForce


# add constraints with the Lagrange method
# constr list:[['r', 1 , 2, 1.5], ['a', 1, 2, 3]], starting from 1
def addConstDE(geomArr, forceArr, targetDE, E1 = 0.0, E2 = 0.0, forceArr1 = None, forceArr2 = None): # E1, E2, forceArr1, forceArr2 used only for fix-dE opt
    global LAMBDA_DE
    constrR = []
    constrA = []
    constrD = []
    constrE = []
    newForce = forceArr[:]
    targetDE = targetDE * 96485 / 4184 / 627.51
    index = 0
    dL_dlambda = E1 - E2 - targetDE
    dCondition_dR = numpy.zeros(shape=(1, NUM_ATOM * 3 + len(LAMBDAS)))
    for i in range(NUM_ATOM * 3):
        dCondition_dR[0, i] = forceArr1[i] - forceArr2[i]
    if LAMBDA_DE == []:
        LAMBDA_DE.append(0)
    dCondition_dR = LAMBDA_DE * dCondition_dR
    for i in range(len(newForce)):
        newForce[i] += dCondition_dR[0, i]
    newForce.append(dL_dlambda)
    print(f'The current multiplier for fix-dE optimization is {LAMBDA_DE}')
    return newForce


def writeGjf(Geom, Header, Tail, Name):
    f = open(Name, 'w+')
    f.write(Header)
    f.write('\n')
    if ISONIOM:
        for i in range(NUM_ATOM):
            f.write('{ele}  {x:.8f}  {y:.8f}  {z:.8f}'.format(
                ele=LIST_ELEMENT[i], x=float(Geom[0, i * 3]), y=float(Geom[0, i * 3 + 1]), z=float(Geom[0, i * 3 + 2]))
            + ' ' +ONIOMLAYERINFO[i])
            f.write('\n')
    else:
        for i in range(NUM_ATOM):
            f.write('{ele}  {x:.8f}  {y:.8f}  {z:.8f}'.format(
                ele=LIST_ELEMENT[i], x=float(Geom[0, i * 3]), y=float(Geom[0, i * 3 + 1]), z=float(Geom[0, i * 3 + 2])))
            f.write('\n')
    f.write('\n')
    f.write(Tail)
    f.write('\n')
    f.close()


def writeORCA(Geom, Header, Tail, Name):
    f = open(Name, 'w+')
    f.write(Header)
    f.write('\n')
    for i in range(NUM_ATOM):
        f.write('{ele}  {x}  {y}  {z}'.format(
            ele=LIST_ELEMENT[i], x=float(Geom[0, i * 3]), y=float(Geom[0, i * 3 + 1]), z=float(Geom[0, i * 3 + 2])))
        f.write('\n')
    f.write('*\n')
    f.write(Tail)
    f.write('\n')
    f.close()


def writeXYZ(Geom, Name):
    f = open(Name, 'w+')
    f.write(str(NUM_ATOM))
    f.write('\n\n')
    for i in range(NUM_ATOM):
        f.write('{ele}  {x}  {y}  {z}'.format(
            ele=LIST_ELEMENT[i], x=Geom[0, i * 3], y=Geom[0, i * 3 + 1], z=Geom[0, i * 3 + 2]))
        f.write('\n')
    f.write('\n')
    f.close()

def writeBAGEL(Geom, Model, Name, State = 0, Mult = 1):
    #if not os.path.isfile(Model):
    #        raise Exception('You used BAGEL but no model input found!')
    bagel = ''
    with open(Model) as f:
        for l in f:
            if 'geometry' in l:
                bagel += geom2Json(LIST_ELEMENT, Geom)
            elif 'target' in l:
                bagel += f'"target" : {State},\n'
            elif 'nspin' in l:
                bagel += f'"nspin": {Mult - 1},\n'
            else:
                bagel += l
    f = open(Name, 'w+')
    f.write(bagel)
    f.close()

def _normalize_td_vector(vec):
    norm = math.sqrt(sum(v * v for v in vec.values()))
    if norm == 0:
        return {}
    return {k: v / norm for k, v in vec.items()}


def parseGaussianTDStates(path):
    """Parse the Excited State blocks of a Gaussian TD-DFT output."""
    states = []
    current = None
    with open(path, errors="replace") as f:
        for line in f:
            m = re.match(r"\s*Excited State\s+(\d+):", line)
            if m:
                if current and current["vector"]:
                    states.append(current)
                current = {"root": int(m.group(1)), "energy": None, "vector": {}}
                e = re.search(r"(-?[0-9.]+)\s*eV", line)
                if e:
                    current["energy"] = float(e.group(1))
                continue
            if current is not None:
                m = re.match(r"\s*(\S+)\s*->\s*(\S+)\s+(-?[0-9.]+)", line)
                if m:
                    current["vector"][(m.group(1), m.group(2))] = float(m.group(3))
                elif current["vector"] and (
                        "This state for optimization" in line
                        or "Total Energy, E(TD-HF/TD-DFT)" in line
                        or "SavETr:" in line
                        or "CISGrd:" in line):
                    states.append(current)
                    current = None
    if current and current["vector"]:
        states.append(current)
    # Deduplicate by root, keep the first complete block.
    unique = {}
    for s in states:
        if s["root"] not in unique:
            s["vector"] = _normalize_td_vector(s["vector"])
            unique[s["root"]] = s
    return [unique[k] for k in sorted(unique)]


def parseORCATDStates(path, manifold="singlet"):
    """Parse ORCA TD-DFT state blocks, optionally selecting a spin manifold."""
    states = []
    current = None
    current_manifold = None
    local_root = 0
    with open(path, errors="replace") as f:
        for line in f:
            low = line.lower()
            if "excited states (singlets)" in low or "excited states (singlet)" in low:
                current_manifold = "singlet"
                local_root = 0
                continue
            if "excited states (triplets)" in low or "excited states (triplet)" in low:
                current_manifold = "triplet"
                local_root = 0
                continue
            if "sf-tda excited states" in low or "spin-flip" in low and "excited states" in low:
                current_manifold = "sf"
                local_root = 0
                continue
            m = re.match(r"\s*STATE\s+(\d+):\s+E=\s+(-?[0-9.]+)\s+au", line)
            if m:
                local_root += 1
                if current and current["vector"]:
                    states.append(current)
                current = {
                    "root": local_root,
                    "global": int(m.group(1)),
                    "energy": float(m.group(2)),
                    "vector": {},
                    "manifold": current_manifold,
                }
                continue
            if current is not None:
                m = re.match(
                    r"\s*(\d+[ab]?)\s*->\s*(\d+[ab]?)\s*:\s*"
                    r"([0-9.]+)(?:\s*\(c=\s*(-?[0-9.]+)\))?", line)
                if m:
                    if m.group(4) is not None:
                        coeff = float(m.group(4))
                    else:
                        coeff = math.sqrt(max(float(m.group(3)), 0.0))
                    current["vector"][(m.group(1), m.group(2))] = coeff
    if current and current["vector"]:
        states.append(current)

    unique = {}
    for s in states:
        if manifold and s["manifold"] not in (None, manifold):
            continue
        key = s["root"]
        if key not in unique:
            s["vector"] = _normalize_td_vector(s["vector"])
            unique[key] = s
    return [unique[k] for k in sorted(unique)]


def _td_cosine(v1, v2):
    if not v1 or not v2:
        return 0.0
    common = set(v1) & set(v2)
    if not common:
        return 0.0
    dot = sum(v1[k] * v2[k] for k in common)
    n1 = math.sqrt(sum(v * v for v in v1.values()))
    n2 = math.sqrt(sum(v * v for v in v2.values()))
    return abs(dot) / (n1 * n2)


def _set_gaussian_root(td, root):
    if not td:
        return td
    if re.search(r"root\s*=\s*\d+", td, re.I):
        return re.sub(r"root\s*=\s*\d+", f"root={root}", td, count=1, flags=re.I)
    m = re.search(r"td\s*=\s*\(([^)]*)\)", td, re.I)
    if m:
        inner = m.group(1).rstrip()
        if inner:
            inner += ","
        return td[:m.start(1)] + inner + f"root={root}" + td[m.end(1):]
    return td


def _set_gaussian_root_in_header(header, root):
    def repl(m):
        inner = m.group(1).rstrip()
        if re.search(r"root\s*=\s*\d+", inner, re.I):
            inner = re.sub(r"root\s*=\s*\d+", f"root={root}", inner, count=1, flags=re.I)
        else:
            inner = (inner + "," if inner else "") + f"root={root}"
        return f"td=({inner})"
    return re.sub(r"td\s*=\s*\(([^)]*)\)", repl, header, count=1, flags=re.I)


def _set_orca_root(tail, root):
    m = re.search(r"(?is)(%\s*(?:tddft|cis)\b.*?\bend\b)", tail)
    if not m:
        return tail
    block = m.group(1)
    if re.search(r"(?i)\biroot\s+\d+", block):
        block = re.sub(r"(?i)\biroot\s+\d+", f"iroot {root}", block, count=1)
    else:
        block = re.sub(r"(?i)\bend\b", f"iroot {root}\nend", block, count=1)
    return tail[:m.start()] + block + tail[m.end():]


def _orca_td_block(tail):
    m = re.search(r"(?is)(%\s*(?:tddft|cis)\b.*?\bend\b)", tail)
    return m.group(1) if m else ""


def _multiwfn_call(multiwfn, fchk, stdin_text):
    try:
        proc = subprocess.run(
            f"{multiwfn} {fchk}", shell=True, input=stdin_text,
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            timeout=300)
        return proc.stdout.splitlines()
    except Exception as exc:
        print(f'Warning: Multiwfn call failed: {exc}')
        return []


def _gen_nto(multiwfn, fchk_input, log_input, state_index, nto_fchk):
    cmd = f"18\n6\n{log_input}\n{state_index}\n2\n{nto_fchk}\n"
    lines = _multiwfn_call(multiwfn, fchk_input, cmd)
    eigens = []
    homoi = 0
    in_eigens = False
    for line in lines:
        m = re.match(r"\s*Orbitals from\s*(\d+)\s*to\s*(\d+)\s*are occupied", line)
        if m:
            homoi = int(m.group(2))
        if "The highest 10 eigenvalues of NTO pairs" in line:
            in_eigens = True
        elif "Sum of all eigenvalues" in line:
            in_eigens = False
        elif in_eigens:
            eigens.extend(float(x) for x in line.split())
    return eigens, homoi


def _set_occ_for_hole(multiwfn, nto_fchk, molden_out, eigens, homoi):
    current = homoi - 10
    if current > 0:
        cmd = f"6\n26\n1-{current}\n0\n"
    else:
        cmd = "6\n26\n"
    current = homoi
    for e in eigens:
        cmd += f"{current}\n{max(e, 1e-12) ** 0.25:.6f}\n"
        current -= 1
    cmd += f"00\n-1\n100\n2\n6\n{molden_out}\n"
    _multiwfn_call(multiwfn, nto_fchk, cmd)


def _set_occ_for_electron(multiwfn, nto_fchk, molden_out, eigens, homoi):
    cmd = f"6\n26\n1-{homoi}\n0\n"
    current = homoi + 1
    for e in eigens:
        cmd += f"{current}\n{max(e, 1e-12) ** 0.25:.6f}\n"
        current += 1
    cmd += f"00\n-1\n100\n2\n6\n{molden_out}\n"
    _multiwfn_call(multiwfn, nto_fchk, cmd)


def _calc_nto_overlap(multiwfn, molden1, molden2, grid=2):
    cmd = f"\n5\n0\n1\n*,{molden2}\n1\n{grid}\n"
    lines = _multiwfn_call(multiwfn, molden1, cmd)
    in_integral = False
    for line in lines:
        if "Summing up all value and multiply differential element" in line:
            in_integral = True
        elif in_integral:
            try:
                return float(line.strip())
            except ValueError:
                continue
    return 0.0


def _prepare_nto(multiwfn, fchk, log, state_index, prefix):
    nto_fchk = prefix + "_nto.fchk"
    hole = prefix + "_hole.molden"
    electron = prefix + "_electron.molden"
    eigens, homoi = _gen_nto(multiwfn, fchk, log, state_index, nto_fchk)
    if homoi == 0 or not eigens:
        return None, None
    _set_occ_for_hole(multiwfn, nto_fchk, hole, eigens, homoi)
    _set_occ_for_electron(multiwfn, nto_fchk, electron, eigens, homoi)
    return hole, electron


def prepareGaussianTDStep(Geom, NStep, Header_A, Tail1, mult1):
    """Run a vertical TD-DFT calculation and choose the root before the force job."""
    global HEADER_A, TD1, TD_ROOT_A, TD_TARGET_A, TD_NTO_TARGET_A
    if not TRACK_TD or TD_NSTATES_A == 0:
        return Header_A
    vheader = re.sub(r"(?i)\bforce\b", "", Header_A)
    if "guess=read" not in vheader.lower():
        vheader = vheader.replace("nosymm", "guess=read nosymm")
    vg = f"JOBS/{NStep}_A_vert.gjf"
    writeGjf(Geom, vheader, Tail1, vg)
    os.system(f"{PROG_COMM} {vg}")
    vlog = f"JOBS/{NStep}_A_vert.log"
    states = parseGaussianTDStates(vlog)
    if not states:
        print("Warning: vertical TD-DFT produced no states; keeping the current root.")
        return Header_A
    if TD_TRACK_MODE == 'nto' and MULTIWFN_COMM:
        vfchk = f"JOBS/{NStep}_A_vert.fchk"
        os.system(f"{FORMCHK_COMM} a.chk {vfchk} > /dev/null 2>&1")
        if not os.path.exists(vfchk):
            print("Warning: formchk failed for the vertical job; using coefficient mode for this step.")
            chosen = _select_td_state(states, TD_TARGET_A, TD_ROOT_A)
            TD_TARGET_A = chosen["vector"]
        else:
            target = TD_NTO_TARGET_A
            if target is None:
                prefix = f"JOBS/nto_{NStep}_A_vert_target"
                hole, electron = _prepare_nto(MULTIWFN_COMM, vfchk, vlog,
                                              TD_ROOT_A, prefix)
                if hole:
                    TD_NTO_TARGET_A = (hole, electron)
                chosen = next((s for s in states if s["root"] == TD_ROOT_A),
                              states[0])
            else:
                best = None
                best_overlap = -1.0
                best_paths = None
                for i in range(1, TD_NSTATES_A + 1):
                    prefix = f"JOBS/nto_{NStep}_A_vert_s{i}"
                    hole, electron = _prepare_nto(MULTIWFN_COMM, vfchk, vlog,
                                                  i, prefix)
                    if not hole:
                        continue
                    overlap = (_calc_nto_overlap(MULTIWFN_COMM, target[0], hole)
                               + _calc_nto_overlap(MULTIWFN_COMM, target[1], electron))
                    print(f"NTO overlap A state {i}: {overlap:.5f}")
                    if overlap > best_overlap:
                        best_overlap = overlap
                        best = i
                        best_paths = (hole, electron)
                if best is None:
                    chosen = _select_td_state(states, TD_TARGET_A, TD_ROOT_A)
                    TD_TARGET_A = chosen["vector"]
                else:
                    chosen = next((s for s in states if s["root"] == best), states[0])
                    TD_NTO_TARGET_A = best_paths
    else:
        chosen = _select_td_state(states, TD_TARGET_A, TD_ROOT_A)
        TD_TARGET_A = chosen["vector"]
    if chosen["root"] != TD_ROOT_A:
        print(f"TD tracking: state A root changes {TD_ROOT_A} -> "
              f"{chosen['root']} at step {NStep} (vertical).")
    TD_ROOT_A = chosen["root"]
    TD1 = _set_gaussian_root(TD1, TD_ROOT_A)
    HEADER_A = _set_gaussian_root_in_header(Header_A, TD_ROOT_A)
    return HEADER_A


def trackTDStatesNTO(Geom, NStep, mult1, mult2, state1, state2):
    global HEADER_A, HEADER_B, TAIL1, TAIL2, TD1, TD2
    global TD_ROOT_A, TD_ROOT_B, TD_NTO_TARGET_A, TD_NTO_TARGET_B
    if not TRACK_TD or PROG not in ('gaussian', 'orca') or not MULTIWFN_COMM:
        return
    changed = False
    for state in ('A', 'B'):
        if state == 'A':
            nstates, root, target = TD_NSTATES_A, TD_ROOT_A, TD_NTO_TARGET_A
        else:
            nstates, root, target = TD_NSTATES_B, TD_ROOT_B, TD_NTO_TARGET_B
        if nstates == 0:
            continue
        log = f'JOBS/{NStep}_{state}.log'
        if PROG == 'gaussian':
            chk = 'a.chk' if state == 'A' else 'b.chk'
            input_file = f'JOBS/{NStep}_{state}.fchk'
            os.system(f'{FORMCHK_COMM} {chk} {input_file} > /dev/null 2>&1')
            if not os.path.exists(input_file):
                print(f'Warning: formchk failed for {chk}; NTO tracking skipped.')
                continue
        else:
            base = 'a' if state == 'A' else 'b'
            input_file = f'JOBS/{NStep}_{state}.molden'
            os.system(f'{ORCA2MKL_COMM} JOBS/{base} -molden > /dev/null 2>&1')
            src = f'JOBS/{base}.molden.input'
            if os.path.exists(src):
                os.system(f'mv -f {src} {input_file}')
            if not os.path.exists(input_file):
                print(f'Warning: orca_2mkl failed for {base}.gbw; NTO tracking skipped.')
                continue
        if target is None:
            prefix = f'JOBS/nto_{NStep}_{state}_target'
            hole, electron = _prepare_nto(MULTIWFN_COMM, input_file, log, root, prefix)
            if hole:
                if state == 'A':
                    TD_NTO_TARGET_A = (hole, electron)
                else:
                    TD_NTO_TARGET_B = (hole, electron)
            continue
        best = None
        best_overlap = -1.0
        best_paths = None
        for i in range(1, nstates + 1):
            prefix = f'JOBS/nto_{NStep}_{state}_s{i}'
            hole, electron = _prepare_nto(MULTIWFN_COMM, input_file, log, i, prefix)
            if not hole:
                continue
            overlap = (_calc_nto_overlap(MULTIWFN_COMM, target[0], hole)
                       + _calc_nto_overlap(MULTIWFN_COMM, target[1], electron))
            print(f'NTO overlap {state} state {i}: {overlap:.5f}')
            if overlap > best_overlap:
                best_overlap = overlap
                best = i
                best_paths = (hole, electron)
        if best is None:
            continue
        if best != root:
            print(f'TD tracking (NTO): state {state} root changes {root} -> {best} '
                  f'at step {NStep}.')
            if state == 'A':
                TD_ROOT_A = best
            else:
                TD_ROOT_B = best
            changed = True
        if state == 'A':
            TD_NTO_TARGET_A = best_paths
        else:
            TD_NTO_TARGET_B = best_paths

    if changed:
        if PROG == 'gaussian':
            TD1 = _set_gaussian_root(TD1, TD_ROOT_A)
            TD2 = _set_gaussian_root(TD2, TD_ROOT_B)
            HEADER_A = _set_gaussian_root_in_header(HEADER_A, TD_ROOT_A)
            HEADER_B = _set_gaussian_root_in_header(HEADER_B, TD_ROOT_B)
        else:
            TAIL1 = _set_orca_root(TAIL1, TD_ROOT_A)
            TAIL2 = _set_orca_root(TAIL2, TD_ROOT_B)
        runEachStep(Geom, NStep, HEADER_A, HEADER_B, TAIL1, TAIL2,
                    BAGELMODEL, mult1, mult2, state1, state2, tracking=False)
        # Rebuild NTO targets at the accepted roots.
        for state in ('A', 'B'):
            if state == 'A':
                nstates, root = TD_NSTATES_A, TD_ROOT_A
            else:
                nstates, root = TD_NSTATES_B, TD_ROOT_B
            if nstates == 0:
                continue
            log = f'JOBS/{NStep}_{state}.log'
            if PROG == 'gaussian':
                chk = 'a.chk' if state == 'A' else 'b.chk'
                input_file = f'JOBS/{NStep}_{state}.fchk'
                os.system(f'{FORMCHK_COMM} {chk} {input_file} > /dev/null 2>&1')
            else:
                base = 'a' if state == 'A' else 'b'
                input_file = f'JOBS/{NStep}_{state}.molden'
                os.system(f'{ORCA2MKL_COMM} JOBS/{base} -molden > /dev/null 2>&1')
                src = f'JOBS/{base}.molden.input'
                if os.path.exists(src):
                    os.system(f'mv -f {src} {input_file}')
            prefix = f'JOBS/nto_{NStep}_{state}_accepted'
            hole, electron = _prepare_nto(MULTIWFN_COMM, input_file,
                                          log, root, prefix)
            if hole:
                if state == 'A':
                    TD_NTO_TARGET_A = (hole, electron)
                else:
                    TD_NTO_TARGET_B = (hole, electron)




def _td_info_gaussian(td):
    if not td:
        return 0, 1
    n = re.search(r"nstates\s*=\s*(\d+)", td, re.I)
    r = re.search(r"root\s*=\s*(\d+)", td, re.I)
    return (int(n.group(1)) if n else 0), (int(r.group(1)) if r else 1)


def _td_info_orca(tail):
    block = _orca_td_block(tail)
    if not block:
        return 0, 1, None
    if re.search(r"(?i)\bsf\s+true\b", block):
        return 0, 1, "sf"
    n = re.search(r"(?i)\bnroots\s+(\d+)", block)
    r = re.search(r"(?i)\biroot\s+(\d+)", block)
    mult = "triplet" if re.search(r"(?i)\birootmult\s+triplet\b", block) else "singlet"
    root = int(r.group(1)) if r else 1
    if root == 0:
        return 0, 0, mult
    return (int(n.group(1)) if n else 0), root, mult


def initTDTracking():
    global TRACK_TD, TD_NSTATES_A, TD_NSTATES_B, TD_ROOT_A, TD_ROOT_B
    global TD_MANIFOLD_A, TD_MANIFOLD_B, TD_TRACK_MODE
    TD_MANIFOLD_A = None
    TD_MANIFOLD_B = None
    if not TRACK_TD:
        return
    if TD_TRACK_MODE not in ('coefficient', 'nto'):
        print(f'Unknown td_track_mode {TD_TRACK_MODE!r}; using coefficient mode.')
        TD_TRACK_MODE = 'coefficient'
    if TD_TRACK_MODE == 'nto':
        nto_ok = (PROG == 'gaussian' and MULTIWFN_COMM) or \
                 (PROG == 'orca' and MULTIWFN_COMM and ORCA2MKL_COMM)
        if not nto_ok:
            print('NTO tracking requires Gaussian + multiwfn_comm, or ORCA + '
                  'multiwfn_comm + orca2mkl_comm; falling back to coefficient mode.')
            TD_TRACK_MODE = 'coefficient'
    if PROG == 'gaussian':
        TD_NSTATES_A, TD_ROOT_A = _td_info_gaussian(TD1)
        TD_NSTATES_B, TD_ROOT_B = _td_info_gaussian(TD2)
    elif PROG == 'orca':
        TD_NSTATES_A, TD_ROOT_A, TD_MANIFOLD_A = _td_info_orca(TAIL1)
        TD_NSTATES_B, TD_ROOT_B, TD_MANIFOLD_B = _td_info_orca(TAIL2)
    else:
        print('TD tracking is only available for Gaussian and ORCA; disabled.')
        TRACK_TD = False
        return
    if TD_NSTATES_A == 0 and TD_NSTATES_B == 0:
        print('TD tracking requested, but no nstates/nroots were found; disabled.')
        TRACK_TD = False
        return
    print(f'TD tracking enabled ({TD_TRACK_MODE} mode): state A root '
          f'{TD_ROOT_A} / {TD_NSTATES_A} states, state B root '
          f'{TD_ROOT_B} / {TD_NSTATES_B} states.')


def _select_td_state(states, target, current_root):
    if not states:
        return None
    if target is None:
        chosen = next((s for s in states if s["root"] == current_root), states[0])
        return chosen
    scored = [(s, _td_cosine(target, s["vector"])) for s in states]
    best, score = max(scored, key=lambda x: x[1])
    if score < 0.2:
        print(f'Warning: the largest TD-state overlap is only {score:.3f}; '
              'root tracking may be unreliable.')
        chosen = next((s for s in states if s["root"] == current_root), best)
        return chosen
    return best


def trackTDStates(Geom, NStep, mult1, mult2, state1, state2):
    global HEADER_A, HEADER_B, TAIL1, TAIL2, TD1, TD2
    global TD_ROOT_A, TD_ROOT_B, TD_TARGET_A, TD_TARGET_B
    if not TRACK_TD or PROG not in ('gaussian', 'orca'):
        return
    if TD_TRACK_MODE == 'nto':
        trackTDStatesNTO(Geom, NStep, mult1, mult2, state1, state2)
        return
    changed = False
    for state in ('A', 'B'):
        if state == 'A':
            nstates, root, target = TD_NSTATES_A, TD_ROOT_A, TD_TARGET_A
            manifold = TD_MANIFOLD_A
        else:
            nstates, root, target = TD_NSTATES_B, TD_ROOT_B, TD_TARGET_B
            manifold = TD_MANIFOLD_B
        if nstates == 0:
            continue
        log = f'JOBS/{NStep}_{state}.log'
        if PROG == 'gaussian':
            states = parseGaussianTDStates(log)
        else:
            states = parseORCATDStates(log, manifold or 'singlet')
        if not states:
            print(f'Warning: no TD states found in {log}; tracking skipped.')
            continue
        chosen = _select_td_state(states, target, root)
        if chosen is None:
            continue
        if chosen['root'] != root:
            print(f'TD tracking: state {state} root changes {root} -> '
                  f'{chosen["root"]} at step {NStep}.')
            if state == 'A':
                TD_ROOT_A = chosen['root']
            else:
                TD_ROOT_B = chosen['root']
            changed = True

    if changed:
        if PROG == 'gaussian':
            TD1 = _set_gaussian_root(TD1, TD_ROOT_A)
            TD2 = _set_gaussian_root(TD2, TD_ROOT_B)
            HEADER_A = _set_gaussian_root_in_header(HEADER_A, TD_ROOT_A)
            HEADER_B = _set_gaussian_root_in_header(HEADER_B, TD_ROOT_B)
        else:
            TAIL1 = _set_orca_root(TAIL1, TD_ROOT_A)
            TAIL2 = _set_orca_root(TAIL2, TD_ROOT_B)
        runEachStep(Geom, NStep, HEADER_A, HEADER_B, TAIL1, TAIL2,
                    BAGELMODEL, mult1, mult2, state1, state2, tracking=False)

    # Store the accepted state vectors for the next geometry.
    for state in ('A', 'B'):
        if state == 'A':
            nstates, root, manifold = TD_NSTATES_A, TD_ROOT_A, TD_MANIFOLD_A
        else:
            nstates, root, manifold = TD_NSTATES_B, TD_ROOT_B, TD_MANIFOLD_B
        if nstates == 0:
            continue
        log = f'JOBS/{NStep}_{state}.log'
        if PROG == 'gaussian':
            states = parseGaussianTDStates(log)
        else:
            states = parseORCATDStates(log, manifold or 'singlet')
        chosen = _select_td_state(states, None, root)
        if chosen is not None:
            if state == 'A':
                TD_TARGET_A = chosen['vector']
            else:
                TD_TARGET_B = chosen['vector']


def runEachStep(Geom, NStep, Header_A, Header_B, Tail1, Tail2, BagelModel, mult1, mult2, state1, state2, tracking=True):
    if PROG == 'gaussian':
        if tracking and TRACK_TD and TD_NSTATES_A > 0:
            Header_A = prepareGaussianTDStep(Geom, NStep, Header_A, Tail1, mult1)
        writeGjf(Geom, Header_A, Tail1, f'JOBS/{NStep}_A.gjf')
        writeGjf(Geom, Header_B, Tail2, f'JOBS/{NStep}_B.gjf')
        os.system(f'{PROG_COMM} JOBS/{NStep}_B.gjf')
        os.system(f'{PROG_COMM} JOBS/{NStep}_A.gjf')
    elif PROG == 'orca':
        writeORCA(Geom, Header_A, Tail1, f'JOBS/{NStep}_A.inp')
        writeORCA(Geom, Header_B, Tail2, f'JOBS/{NStep}_B.inp')
        os.system(f'{PROG_COMM} JOBS/{NStep}_B.inp > JOBS/{NStep}_B.log')
        os.system(f'{PROG_COMM} JOBS/{NStep}_A.inp > JOBS/{NStep}_A.log')
        if DELETE_GBW:
            os.system(f'rm -rf JOBS/{NStep}_B.gbw')
            os.system(f'rm -rf JOBS/{NStep}_A.gbw')
        else:
            os.system(f'mv JOBS/{NStep}_B.gbw  JOBS/b.gbw')
            os.system(f'mv JOBS/{NStep}_A.gbw  JOBS/a.gbw')
        writeXYZ(Geom, f'JOBS/{NStep}.xyz')
    elif PROG == 'xtb':
        writeXYZ(Geom, f'JOBS/{NStep}_A.xyz')
        writeXYZ(Geom, f'JOBS/{NStep}_B.xyz')
        for state, chg, mult, kwd in (
                ('B', CHARGE2, mult2, KWD2),
                ('A', CHARGE1, mult1, KWD1)):
            uhf = max(int(mult) - 1, 0)
            cmd = (f'cd JOBS && {PROG_COMM} {NStep}_{state}.xyz '
                   f'--chrg {chg} --uhf {uhf} --grad {kwd} '
                   f'> {NStep}_{state}.log 2>&1')
            os.system(cmd)
        writeXYZ(Geom, f'JOBS/{NStep}.xyz')
    elif PROG == 'bagel':
        writeBAGEL(Geom, BAGELMODEL, f'JOBS/{NStep}_A.json', Mult = mult1, State = state1)
        writeBAGEL(Geom, BAGELMODEL, f'JOBS/{NStep}_B.json', Mult = mult2, State = state2)
        os.system(f'{PROG_COMM} JOBS/{NStep}_B.json > JOBS/{NStep}_B.log')
        os.system(f'{PROG_COMM} JOBS/{NStep}_A.json > JOBS/{NStep}_A.log')
        writeXYZ(Geom, f'JOBS/{NStep}.xyz')

    if tracking and TRACK_TD and PROG == 'orca':
        trackTDStates(Geom, NStep, mult1, mult2, state1, state2)


def getG(NStep, state1 = 0, state2 = 0):
    global LAMBDAS
    geomArr, f1, E1 = readForceAndGeom(f'JOBS/{NStep}_A.log', state1)
    f1 = addConstLag(geomArr, f1, CONSTRAINTS)
    geomArr, f2, E2 = readForceAndGeom(f'JOBS/{NStep}_B.log', state2)
    f2 = addConstLag(geomArr, f2, CONSTRAINTS)
    f1 = -numpy.array(f1)
    f2 = -numpy.array(f2)
    xVec = (f1 - f2)  # Please check this sign here
    xVecNorm = xVec / numpy.linalg.norm(xVec)
    # In Chem Phys Lett (1994) 223: 269 xVecNorm is used, although in Harvey's
    # work xVec is used herein
    fVec = (E1 - E2) * xVecNorm
    # fVec = (E1-E2)*xVec #if use this, f will be rather small, resulting in
    # inefficient optimization with repsect to dE
    gVec = (f1 - numpy.dot(xVecNorm, f1) * xVecNorm)  # *0.001 may help BGFS\
    effiecient_g = fVec + gVec
    #if FIX_DE == 0:
    #    effiecient_g = addConstLag(geomArr, effiecient_g.tolist(), CONSTRAINTS)
    #else:
    #    effiecient_g = addConstLag(geomArr, effiecient_g.tolist(), CONSTRAINTS,\
    #     E1 = E1, E2 = E2, forceArr1 = f1.tolist(), forceArr2 = f2.tolist())
    if FIX_DE != 0:
        effiecient_g = addConstDE(geomArr, effiecient_g.tolist(), FIX_DE,\
            E1 = E1, E2 = E2, forceArr1 = f1.tolist(), forceArr2 = f2.tolist())
    geomArr.extend(LAMBDAS)
    geomArr.extend(LAMBDA_DE)
    effiecient_g = numpy.array(effiecient_g)
    return numpy.mat(geomArr), effiecient_g, E1, E2

def propagationBFGS(X0, Gk, Bk, step_scale=1.0):
    global LAMBDAS
    global LAMBDA_DE
    G = numpy.asarray(Gk, dtype=float).reshape(-1)
    try:
        dk = -numpy.linalg.solve(numpy.asarray(Bk, dtype=float), G)
    except numpy.linalg.LinAlgError:
        print('Warning: singular BFGS Hessian, falling back to steepest descent.')
        dk = -G
    dk = dk * step_scale
    print(f'Quasi-Newton step norm (BFGS, scale={step_scale}): '
          f'{numpy.linalg.norm(dk):.6f}')
    XNew = X0 + numpy.mat(dk)
    if len(LAMBDAS) != 0:
        LAMBDAS = XNew[0, -len(LAMBDAS) - len(LAMBDA_DE) : -len(LAMBDA_DE)].tolist()[0]
    if LAMBDA_DE != []:
        LAMBDA_DE = [XNew[0, -1]]
    return XNew

def propagationGDIIS(Xs, Gs, Hs):
    # Produce a new geometry based on the GDIIS algorith, see https://manual.q-chem.com/5.3/A1.S7.html
    global LAMBDAS
    global LAMBDA_DE
    dimension = len(Xs)
    if len(Hs) != len(Xs):
        raise Exception('Runtime exception: H and X dimensions are different.')
    EMat = numpy.mat(numpy.zeros(shape=(dimension, NUM_ATOM * 3 + len(LAMBDAS) + len(LAMBDA_DE))))

    H_mean = Hs[0]
    for i in range(1, dimension):
        H_mean += Hs[i]
    H_mean /= dimension
    try:
        Hinv = H_mean.I
    except (AttributeError, numpy.linalg.LinAlgError):
        Hinv = numpy.mat(numpy.linalg.pinv(numpy.asarray(H_mean, dtype=float)))
    for i in range(dimension):
        # print(Hs[i])
        # EMat[i] = (Hs[i].I * numpy.mat(Gs[i]).T).flatten()
        EMat[i] = (Hinv * numpy.mat(Gs[i]).T).flatten()
        # EMat[i] = (Gs[i].T).flatten()
    onesBlock = numpy.mat(numpy.ones(dimension))
    # construct the Bmat: B 1|1 0, Bij = ei*ej
    BMat = numpy.block([[EMat * EMat.T, onesBlock.T],
                        [onesBlock, numpy.mat([0])]])
    y = numpy.append(numpy.zeros(dimension), 1)
    try:
        c = numpy.linalg.solve(BMat, y)
    except numpy.linalg.LinAlgError:
        # Linearly dependent history (common for small/linear systems):
        # fall back to a least-squares solution instead of aborting.
        c = numpy.linalg.lstsq(numpy.asarray(BMat, dtype=float),
                               numpy.asarray(y, dtype=float), rcond=None)[0]
    c = numpy.delete(c, -1)  # delete the last element, lambda, in c vector
    XNew_prime = numpy.mat(numpy.zeros(NUM_ATOM * 3 + len(LAMBDAS) + len(LAMBDA_DE)))
    GNew_prime = numpy.mat(numpy.zeros(NUM_ATOM * 3 + len(LAMBDAS) + len(LAMBDA_DE)))
    HNew_prime = numpy.mat(numpy.zeros(shape=(NUM_ATOM * 3 + len(LAMBDAS) + len(LAMBDA_DE), NUM_ATOM * 3 + len(LAMBDAS) + len(LAMBDA_DE))))
    for i in range(dimension):
        XNew_prime += Xs[i] * c[i]
        GNew_prime += Gs[i] * c[i]
        HNew_prime += Hs[i] * c[i]
    # XNew = XNew_prime - GNew_prime
    XNew = XNew_prime - (Hinv * numpy.mat(GNew_prime).T).flatten()
    # XNew = XNew_prime - (HNew_prime.I * numpy.mat(GNew_prime).T).flatten()

    #LAMBDAS = XNew[0, NUM_ATOM * 3 - len(LAMBDAS) + 1:].tolist()[0]
    if len(LAMBDAS) != 0:
        LAMBDAS = XNew[0, -len(LAMBDAS) - len(LAMBDA_DE) : -len(LAMBDA_DE)].tolist()[0]
    if LAMBDA_DE != []:
        LAMBDA_DE = [XNew[0, -1]]
    return XNew


def propagationGEDIIS(Xs, Gs, Hs,
                      Es):  # Produce a new geometry based on the GEDIIS algorith (J. Chem. Theory Comput. 2006, 2, 835-839)
    # Note that the energy to be minimized should not be E1 or E2, but produced from the pritimive function of G (not implemented yet)
    dimension = len(Xs)
    if len(Hs) != len(Xs):
        raise Exception('Runtime exception: H and X numbers are different.')
    EMat = numpy.mat(numpy.zeros(shape=(dimension, dimension)))
    for i in range(dimension):
        EMat[i, i] = 0
        for j in range(i + 1, dimension):
            EMat[i, j] = -1 * numpy.dot(Gs[i] - Gs[j],
                                        numpy.array((Xs[i] - Xs[j])).flatten())  # Gs is force rather than gradient
            EMat[j, i] = EMat[i, j]
    onesBlock = numpy.mat(numpy.ones(dimension))
    BMat = numpy.block([[EMat, onesBlock.T], \
                        [onesBlock, numpy.mat([0])]])
    y = numpy.append(-1 * numpy.array(Es), 1)
    c = numpy.linalg.solve(BMat, y)
    c = numpy.delete(c, -1)  # delete the last element, lambda, in c vector
    XNew_prime = numpy.mat(numpy.zeros(NUM_ATOM * 3))
    GNew_prime = numpy.mat(numpy.zeros(NUM_ATOM * 3))
    for i in range(dimension):
        XNew_prime += Xs[i] * c[i]
        GNew_prime += Gs[i] * c[i]
    XNew = XNew_prime + GNew_prime
    return XNew


def MaxStep(X0, XNew, factor=1):
    dX = numpy.asarray(XNew - X0, dtype=float)
    rawNorm = numpy.linalg.norm(dX)
    dX *= factor
    scaledNorm = numpy.linalg.norm(dX)
    if scaledNorm > MAX_STEP_SIZE and scaledNorm > 0:
        dX = dX * MAX_STEP_SIZE / scaledNorm
    appliedNorm = numpy.linalg.norm(dX)
    print(f'Step norm: raw={rawNorm:.6f}, scaled={scaledNorm:.6f}, '
          f'applied={appliedNorm:.6f} (factor={factor}, cap={MAX_STEP_SIZE})')
    return X0 + dX


def HessianUpdator(Bk, yk, sk, legacy=False):
    if legacy:
        # Original PSB update (the old code returned Bk_PSB) kept for the
        # tuned hybrid/GDIIS path.  It is written without 1x1 matrix-to-float
        # conversions and with a guard against a zero displacement.
        B = numpy.asarray(Bk, dtype=float)
        s = numpy.asarray(sk, dtype=float).reshape(-1)
        y = numpy.asarray(yk, dtype=float).reshape(-1)
        ss = float(s @ s)
        if ss < 1e-14:
            return numpy.mat(B)
        v = y - B @ s
        sv = float(s @ v)
        Bnew = B + (numpy.outer(v, s) + numpy.outer(s, v)) / ss \
            - (sv / ss ** 2) * numpy.outer(s, s)
        Bnew = 0.5 * (Bnew + Bnew.T)
        return numpy.mat(Bnew)

    # True BFGS update of the Hessian matrix:
    # B_{k+1} = B_k + y*y^T/(s^T y) - (B_k s)(B_k s)^T/(s^T B_k s)
    B = numpy.asarray(Bk, dtype=float)
    s = numpy.asarray(sk, dtype=float).reshape(-1)
    y = numpy.asarray(yk, dtype=float).reshape(-1)
    sy = float(s @ y)
    if sy <= 1e-12 * max(numpy.linalg.norm(s) * numpy.linalg.norm(y), 1.0):
        # Non-positive curvature: skip the update instead of destroying B.
        return numpy.mat(B)
    Bs = B @ s
    sBs = float(s @ Bs)
    if abs(sBs) < 1e-14:
        return numpy.mat(B)
    Bnew = B + numpy.outer(y, y) / sy - numpy.outer(Bs, Bs) / sBs
    Bnew = 0.5 * (Bnew + Bnew.T)
    # GDIIS inverts the averaged Hessian, so keep it positive definite.
    eigval, eigvec = numpy.linalg.eigh(Bnew)
    floor = 1e-8 * max(abs(eigval[-1]), 1.0)
    if eigval[0] < floor:
        eigval = numpy.maximum(eigval, floor)
        Bnew = eigvec @ numpy.diag(eigval) @ eigvec.T
        Bnew = 0.5 * (Bnew + Bnew.T)
    return numpy.mat(Bnew)


def BFGS(X0, G0, B0, nstep, state1 = 0, state2 = 0, mult1 = 1, mult2 = 1,
         legacy=False, step_scale=1.0):
    print(f'\nNow Entering BFGS Step {nstep}')
    XNew = propagationBFGS(X0, G0, B0, step_scale=step_scale)
    XNew = MaxStep(X0, XNew)
    runEachStep(XNew, nstep + 1, HEADER_A, HEADER_B, TAIL1, TAIL2, BAGELMODEL, mult1, mult2, state1, state2)
    sk = XNew - X0
    _, GNew, E1, E2 = getG(nstep + 1, state1 = state1, state2 = state2)
    yk = numpy.mat(GNew - G0)
    Bk = HessianUpdator(B0, yk, sk, legacy=legacy)
    return [XNew, GNew, Bk, E1, E2]


def GDIIS(Xs, Gs, Bs, nstep, Es, flag='gdiis', state1 = 0, state2 = 0, mult1 = 1, mult2 = 1):
    print(f'\nNow Entering GDIIS Step {nstep}')
    XNew = propagationGDIIS(Xs, Gs, Bs)
    if flag == 'gediis':
        XNew2 = GEDIISpropagation(Xs, Gs, Bs, Es)
        XNew = XNew * 0.5 + XNew2 * 0.5
    factor = 1
    # This deliberately reproduces the historical behaviour: the norm of the
    # whole GDIIS history is compared with the threshold.  It was part of the
    # tuned GDIIS parameters and performs better on the MECP test set.
    if numpy.linalg.norm(Gs) < THRESH_RMS_G * 10:
        factor = REDUCED_FACTOR
    XNew = MaxStep(Xs[-1], XNew, factor)
    runEachStep(XNew, nstep + 1, HEADER_A, HEADER_B, TAIL1, TAIL2, BAGELMODEL, mult1, mult2, state1, state2)
    sk = XNew - Xs[-1]
    _, GNew, E1, E2 = getG(nstep + 1, state1 = state1, state2 = state2)
    yk = numpy.mat(GNew - Gs[-1])
    Bk = HessianUpdator(Bs[-1], yk, sk, legacy=True)
    return [XNew, GNew, Bk, E1, E2]


def isConverged(E1, E2, X0, X1, G1, step=None):
    n3 = NUM_ATOM * 3
    dE = E2 - E1
    if FIX_DE != 0:
        dE = -dE - FIX_DE * 96485 / 4184 / 627.51
    dX = numpy.asarray(X0 - X1, dtype=float).reshape(-1)[:n3]
    displacementNorm = numpy.linalg.norm(dX)
    rms = displacementNorm / math.sqrt(n3)
    maxDis = 0
    for i in range(0, n3, 3):
        dist = math.sqrt(dX[i] ** 2 + dX[i + 1] ** 2 + dX[i + 2] ** 2)
        if dist > maxDis:
            maxDis = dist
    gVec = numpy.asarray(G1, dtype=float).reshape(-1)[:n3]
    rmsG = numpy.linalg.norm(gVec) / math.sqrt(n3)
    maxG = numpy.max(numpy.abs(gVec)) if n3 > 0 else 0.0
    dE_isConv, rms_isConv, max_dis_isConv, max_g_isConv, rms_g_isConv = [
        'NO', 'NO', 'NO', 'NO', 'NO']
    conv_flag = 0
    if abs(rms) < THRESH_RMS:
        rms_isConv = 'YES'
        conv_flag += 1
    if abs(dE) < THRESH_dE:
        dE_isConv = 'YES'
        conv_flag += 1
    if abs(maxDis) < THRESH_MAX_DIS:
        max_dis_isConv = 'YES'
        conv_flag += 1
    if abs(maxG) < THRESH_MAX_G:
        max_g_isConv = 'YES'
        conv_flag += 1
    if abs(rmsG) < THRESH_RMS_G:
        rms_g_isConv = 'YES'
        conv_flag += 1
    if step is not None:
        print(f'\n--- Convergence check after step {step} ---')
    print(f'E1 = {E1}\nE2 = {E2}')
    print(f'Geometric step norm       {displacementNorm:5f}')
    if FIX_DE == 0:
        print(
            f'deltaE                    {dE:5f}     {THRESH_dE:5f}     {dE_isConv}')
    else:
        print(
            f'deltaE  (eV)              {(E1 - E2) * 627.51 / (96485 / 4184):5f}')
        print(
            f'deviation of dE (a.u.)    {dE:5f}     {THRESH_dE:5f}     {dE_isConv}')
    print(
        f'RMS Gradient              {rmsG:5f}     {THRESH_RMS_G:5f}     {rms_g_isConv}')
    print(
        f'Maximium Gradient         {maxG:5f}     {THRESH_MAX_G:5f}     {max_g_isConv}')
    print(
        f'RMS Displacement          {rms:5f}     {THRESH_RMS:5f}     {rms_isConv}')
    print(
        f'Maximium Displacement     {maxDis:5f}     {THRESH_MAX_DIS:5f}     {max_dis_isConv}')
    return conv_flag == 5

def runOpt(X0, flag='hybrid', state1 = 0, state2 = 0, mult1 = 0, mult2 = 0):
    X0, G0, E1, E2 = getG(0, state1 = state1, state2 = state2)
    B0 = numpy.mat(numpy.eye(numpy.shape(X0)[1]) * INITIAL_HESSIAN_SCALE)
    print(f'\n****Optimization algorithm: {flag}****')
    print(f'Initial Hessian scale: {INITIAL_HESSIAN_SCALE}')
    # If the starting structure is already a converged MECP (e.g. a restart),
    # do not take an unnecessary first step.
    if isConverged(E1, E2, X0, X0, G0, step=0):
        print('The initial structure already satisfies all convergence criteria.')
        return [0, X0, E1, E2]
    print('The initial structure does not satisfy all convergence criteria.')
    print('If this is a restart from a previously converged MECP, use mode=read')
    print('with the saved wavefunction (a.chk/b.chk or a.gbw/b.gbw); a fresh')
    print('SCF can converge to a different electronic state for multi-solution systems.')
    n_step = 0
    Xs, Bs, Gs, Es = [[], [], [], []]
    if flag == 'gdiis':
        # Seed GDIIS with the initial point so that it can be used from step 0.
        Xs, Bs, Gs, Es = [X0], [B0], [G0], [E1]
    X1, G1, B1, E1, E2 = [None, None, None, 0, 0]
    while True:
        if flag == 'pure' or (flag == 'hybrid' and n_step < 3):
            if flag == 'hybrid':
                legacy = (HYBRID_PRE_UPDATER == 'psb')
                step_scale = HYBRID_PRE_STEP_SCALE
            else:
                legacy = False
                step_scale = BFGS_STEP_SCALE
            X1, G1, B1, E1, E2 = BFGS(
                X0, G0, B0, n_step, state1=state1, state2=state2,
                mult1=mult1, mult2=mult2, legacy=legacy,
                step_scale=step_scale)
        elif flag in ('hybrid', 'gdiis'):
            X1, G1, B1, E1, E2 = GDIIS(Xs, Gs, Bs, n_step, Es, state1 = state1, state2 = state2, mult1 = mult1, mult2 = mult2)
        else:
            raise Exception(f'Unknown optimization algorithm: {flag}')
        if len(Xs) > 3:
            Xs.pop(0)
            Bs.pop(0)
            Gs.pop(0)
            Es.pop(0)
        Xs.append(X1)
        Bs.append(B1)
        Gs.append(G1)
        Es.append(E1)
        n_step += 1
        if isConverged(E1, E2, X0, X1, G1, step=n_step):
            print('****Converged!****')
            return [n_step, X1, E1, E2]
        if n_step > MAX_STEPS:
            raise Exception('Maximium number of steps exceeded.')
        X0 = X1
        G0 = G1
        B0 = B1

def doLST(num_points, header1, header2):
    print('This is an experimental function and only Gaussian is supported.')
    if len(LST1) != len(LST2):
        raise Exception('Two LST geometries does not match!')
    xn = numpy.zeros([NUM_ATOM, 3])
    yn = numpy.zeros([NUM_ATOM, 3])
    for i in range(NUM_ATOM):
        xn[i, 0:] =LST1[0, i*3 : i*3+3]
        yn[i, 0:] =LST2[0, i*3 : i*3+3]
    #Kabsch algorithm in 10.1107/S0567739476001873 for alignment
    R_matrix = yn.T @ xn
    RT_R = R_matrix.T @ R_matrix
    mius, A_matrix = numpy.linalg.eig(RT_R)
    mius = numpy.real(mius)
    mius = numpy.diag(mius)
    for i in range(3):
        mius[i, i] = 1/math.sqrt(mius[i, i])
    B_matrix = (mius @ (R_matrix @ A_matrix).T)
    U_matrix = B_matrix.T @ A_matrix
    print(U_matrix)
    xn = U_matrix @ xn.T
    for i in range(NUM_ATOM):
        LST1[0, i*3 : i*3+3] = xn.T[i, 0:]
    geoInterval = (LST2 - LST1) / (num_points + 1)
    geoms = []
    for i in range(num_points + 1):
        geoms.extend(LST1 + (i + 0) * geoInterval)
    num = 0
    for i in geoms:
        num += 1
        writeGjf(i, header1, '', f'JOBS/{num}_A.gjf')
        writeGjf(i, header2, '', f'JOBS/{num}_B.gjf')
    print('The geometries of the intermediate structures have been generated in JOBS. Do not forget to check if they are correct.')
    print('Do you want to continue running these files?')
    if input() != 'y':
        exit()
    E_A, E_B = [[], []]
    for i in range(num):
        os.system(f'{PROG_COMM} JOBS/{i+1}_A.gjf')
        rubbish1, rubbish2, e1 = readForceAndGeomForGaussian(f'JOBS/{i+1}_A.log')
        os.system(f'{PROG_COMM} JOBS/{i+1}_B.gjf')
        rubbish1, rubbish2, e2 = readForceAndGeomForGaussian(f'JOBS/{i+1}_B.log')
        E_A.append(float(e1))
        E_B.append(float(e2))
    for i in range(num):
        print(f'EA_{i+1} = {E_A[i]}')
        print(f'EB_{i+1} = {E_B[i]}')
        print(f'DE_{i+1} = {E_A[i] - E_B[i]}')
    exit()

def writeConvergedXyz(Geom, Name='converged_cp.xyz', E1=None, E2=None):
    """Write the converged MECP geometry in standard XYZ format."""
    with open(Name, 'w') as f:
        f.write(f'{NUM_ATOM}\n')
        if E1 is not None and E2 is not None:
            dEeV = (E1 - E2) * 27.211386245988
            f.write(f'MECP converged by KST48: E_A={E1:.10f} Eh, '
                    f'E_B={E2:.10f} Eh, dE={dEeV:.6f} eV\n')
        else:
            f.write('MECP converged by KST48\n')
        for i in range(NUM_ATOM):
            f.write('{ele:<2s} {x:14.8f} {y:14.8f} {z:14.8f}\n'.format(
                ele=str(LIST_ELEMENT[i]).capitalize(),
                x=float(Geom[0, i * 3]),
                y=float(Geom[0, i * 3 + 1]),
                z=float(Geom[0, i * 3 + 2])))
    print(f'Converged geometry written to {Name}')


def copyConvergedOutputs(conv_step, prog, prefix='', copy_gbw=True):
    """Copy converged A/B inputs and outputs into the working directory."""
    stem = f'{prefix}_{conv_step}' if prefix else str(conv_step)
    if prog == 'gaussian':
        suffixes = ['gjf', 'log']
    elif prog == 'orca':
        suffixes = ['inp', 'log', 'engrad']
    elif prog == 'xtb':
        suffixes = ['xyz', 'log', 'engrad']
    elif prog == 'bagel':
        suffixes = ['json', 'log', 'xyz']
    else:
        suffixes = ['log']
    for state in ('A', 'B'):
        for suffix in suffixes:
            src = f'JOBS/{conv_step}_{state}.{suffix}'
            dst = f'{stem}_{state}.{suffix}'
            if os.path.exists(src):
                shutil.copy2(src, dst)
                print(f'Copied {src} -> {dst}')
        if prog == 'orca':
            # KST48 redirects ORCA stdout to .log; also expose it as .out.
            src = f'JOBS/{conv_step}_{state}.log'
            dst = f'{stem}_{state}.out'
            if os.path.exists(src):
                shutil.copy2(src, dst)
                print(f'Copied {src} -> {dst}')
    if prog == 'orca' and copy_gbw:
        for gbw in ('a.gbw', 'b.gbw'):
            src = f'JOBS/{gbw}'
            if os.path.exists(src):
                shutil.copy2(src, gbw)
                print(f'Copied {src} -> {gbw}')
    if prog == 'gaussian':
        # Gaussian writes a.chk/b.chk directly into the working directory.
        for chk in ('a.chk', 'b.chk'):
            if os.path.exists(chk):
                print(f'Wavefunction file {chk} is already in the working directory.')


def main():
    global HEADER_A
    global HEADER_B
    global DELETE_GBW
    global GEOM
    global CONSTRAINTS
    print('****KST48 PROGRAM: a powerful tool for MECP locating****')
    print('****By Yumiao Ma, BSJ Institute, 2024/10 Updated****\n')
    if len(sys.argv) < 2:
        raise Exception('No input file found. Please run the program like: python3 kst48.py your_input_file')
    _, inp = sys.argv
    os.makedirs('JOBS', exist_ok=True)
    print('JOBS directory is ready.')
    nprocs, mem, charge, charge2, mult1, mult2, method, runMode, state1, state2 = inputParser(
        sys.argv[1])
    print(f'The current running mode is {runMode}.')
    print(f'The current optimization algorithm is {OPT_METHOD}.')
    if PROG == 'xtb' and runMode != 'normal':
        print('xTB does not use wavefunction read modes; switching to normal mode.')
        runMode = 'normal'
    initTDTracking()
    if FIX_DE != 0:
        print('!!!!!!!!!!')
        print(f'Note: the current program is running on FIX_DE MODE! The target dE (E1 - E2) is {FIX_DE} eV.')
        print('!!!!!!!!!!')
    if  PROG != 'bagel':
        header_1, header_2 = buildInitJob(
            nprocs, mem, charge, charge2, mult1, mult2, method, PROG, runMode)
        print(f'Note: This program is now running on {runMode} mode')
        if runMode == 'noread':
            DELETE_GBW = True
    if LST1.size > 0:
        print('Now you are going to do an LST interpolation between two geometries LST1 and LST2 \
            in your input file. Please input the number of points:')
        numPoints = int(input())
        doLST(numPoints, header_1, header_2)

    if runMode != 'read' and PROG != 'bagel':
        # the preparation phase: run single points or stability calcs to obtain the wavefunction
        print('****Initialization: running the first single point calculations according to the mode****')
        runPrePoint(header_1, header_2, PROG, runMode)
        if runMode == 'stable' or runMode == 'inter_read':
            if PROG == 'orca':
                print('In an RHF calculation in ORCA, it will not restart automatically if an unstability is found. \
    Remember to write UKS when you are handling singlet state! ')
                print('RI is unsupported for stability analysis. It is recommended to MANUALLY obtain the correct wavefunction, \
    and then use the read model of KST48, rather than the stable mode, in order to use RI.')
                os.system(f'cp JOBS/pre_A.gbw JOBS/a.gbw')
                os.system(f'cp JOBS/pre_B.gbw JOBS/b.gbw')
            runMode= 'read'

    # the main loop
    scan_step = 1

    if runMode in ['read', 'normal', 'noread']:
        if PROG != 'bagel':
            method = modifyMETHOD(PROG, method, runMode)
            print('****Initialization OK, now entering main loop****')
            print('****Before that, please check the keywords list****')
            HEADER_A, HEADER_B = buildInitJob(
                nprocs, mem, charge, charge2, mult1, mult2, method, PROG, runMode, Td1=TD1, Td2=TD2)
            print(f'Header A:\n {HEADER_A}')
            print(f'Header B:\n {HEADER_B}')
            if len(FIXEDATOMS) > 0:
                print(f'In addition, the following atoms are fixed:\n {[i + 1 for i in FIXEDATOMS]}')
            print('****If everything is OK, then go to the main loop****\n')
        if SCANS == []:  # normal opt without scan
            runEachStep(GEOM, 0, HEADER_A, HEADER_B, TAIL1, TAIL2, BAGELMODEL, mult1, mult2, state1, state2)
            # run JOBS/0_A and 0_B, to obtain the first gradient
            GEOM, force, E = readForceAndGeom('JOBS/0_A.log')
            conv_step, GEOM, Efinal1, Efinal2 = runOpt(GEOM, flag=OPT_METHOD, state1 = state1, state2 = state2, mult1 = mult1, mult2 = mult2)
            print('****Congrats! MECP has converged****')
            writeConvergedXyz(GEOM, E1=Efinal1, E2=Efinal2)
            copyConvergedOutputs(conv_step, PROG)
        # Run PES Scan
        else:  # SCANS: [ [[r,A,B], [start, num, size] ], ... ]
            initial_cons_num = len(CONSTRAINTS)
            scanVars = [[], []]
            scan_para1 = [float(i) for i in SCANS[0][1]]
            if len(SCANS) == 1:
                SCANS.append([[], [0, 0, 0]])  # add one invalid scan to the 2nd dimension if only 1-D scan is requested
            scan_para2 = [float(i) for i in SCANS[1][1]]
            for i in range(int(scan_para1[1])):
                scanVars[0].append(scan_para1[0] + i * scan_para1[2])
            for i in range(int(scan_para2[1])):
                scanVars[1].append(scan_para2[0] + i * scan_para2[2])
            if scanVars[1] == []:
                scanVars[1].append(-1)  # make sure it contains something  for the following loop to run
            for i in scanVars[0]:
                new_const = SCANS[0][0][:]
                new_const.append(i)
                CONSTRAINTS.append(new_const)
                for j in scanVars[1]:
                    new_const = SCANS[1][0][:]
                    new_const.append(j)
                    CONSTRAINTS.append(new_const)
                    print(f'constraints after pop and append')
                    print(CONSTRAINTS)
                    print(f'****Scan Cycle {i:4f}_{j:4f}****')
                    runEachStep(GEOM, 0, HEADER_A, HEADER_B, TAIL1, TAIL2, BAGELMODEL, mult1, mult2, state1, state2)
                    GEOM, force, E = readForceAndGeom('JOBS/0_A.log')
                    conv_step, GEOM, Efinal1, Efinal2 = runOpt(GEOM, flag=OPT_METHOD, state1 = state1, state2 = state2, mult1 = mult1, mult2 = mult2)
                    print('****Congrats! MECP has converged****\n')
                    prefix = f'{i:4f}_{j:4f}'
                    writeConvergedXyz(GEOM, Name=f'converged_cp_{prefix}.xyz', E1=Efinal1, E2=Efinal2)
                    copyConvergedOutputs(conv_step, PROG, prefix=prefix, copy_gbw=False)
                    CONSTRAINTS.pop(-1)
                CONSTRAINTS.pop(-1)



if __name__ == '__main__':
    main()
