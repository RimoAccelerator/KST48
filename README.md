[English](#english) | [简体中文](#chinese)

<a id="english"></a>

# KST48: A Powerful Tool for MECP locating

KST48 is a purely-python program to locate Minimum Energy Crossing Points (MECPs), based on the searching algorithm by Bearpark, Robb and Schlegal in 1994 (Chemical physics letters, **1994**, 223(3): 269-274.).  An early implement of this algorithm is Harvey's pioneering work in 1998 (Theoretical Chemistry Accounts, **1998**, 99(2): 95-99.), which remains the most popular program to look for MECPs. Harvey's Fortran-based MECP program works in combination with Gaussian: by invoking Gaussian to calculate the forces and energies of the two states, a BFGS minimization algorithm was performed and gives an MECP starting from the input geometry.

KST48 provides a much more user-friendly and extensible solution for MECP locating, with a much more simplified preparation procedure. The optimization is based on the GDIIS algorithm, and is generally as effective. In addition to the locating of MECPs between different spin states by ground-state DFT methods, as implemented in Harvey's program, KST48 also supports the crossing between excited states with TD-DFT methods, or any other situations where the gradient can be read from a standard quantum chemical program.

In addition to the locating of MECP without any geometrical constrains, KST48 supports constrained optimization of bond lengths or angles, as well as the 1D- or 2D- scanning in the 3N-7 dimension of space with E1=E2 satisfied.

![logo](https://github.com/RimoAccelerator/KST48/blob/main/logo_KST48.png)

# Requirements
Python 3

Numpy
(KST48 is written with Numpy 1.19.3. However, it only ultilizes the most basic features of Python and Numpy, and should be compatible with any popular versions)

A quantum chemical program (currently supported are Gaussian, BAGEL and ORCA)

# Usage
1. Put kst48.py in any folder you want, together with a folder names JOBS. The task jobs will be placed here.
2. Prepare an input file:
```
#This subset is required. It controls your quantum chemistry tasks.
nprocs = 8 #processors
mem = 8GB # memory to be used. change this into the maxcore value if you want to use ORCA
method = wb97xd def2sv # your keywords line. It will be presented in the job files. Don't write guess=mix or stable=opt; they will be added automatically.
td1 =  # keywords for TD-DFT of state A (only for Gaussian; please write it in the tail part for ORCA)
td2 = # keywords for TD-DFT of state B (only for Gaussian; please write it in the tail part for ORCA)
mp2 = false #set true for MP2 or doubly hybrid calculation in Gaussian
charge = 0
mult1 = 1 # multiplicity of state A
mult2 = 3 # multiplicity of state B
mode = stable #normal; stable; read; inter_read; noread

#This subset is optional. It controls the convergence threshols, and the details of the GDIIS algorithm. Shown here are the default values.
dE_thresh = 0.000050
rms_thresh = 0.0025
max_dis_thresh = 0.004
max_g_thresh = 0.0007
rms_g_thresh = 0.0005
max_steps = 100
max_step_size = 0.1
reduced_factor = 0.5 # the gdiis stepsize will be reduced by this factor when rms_gradient is close to converge

# This subset controls which program you are using, and how to call them
program = gaussian  #gaussian or orca
gau_comm = 'g16'
orca_comm = '/opt/orca5/orca'
xtb_comm = 'xtb'

#Between *geom and *, write the cartesian coordinate of your initial geometry (in angstrom)
*geom
 C                 -0.03266394   -2.07149616    0.00000000
 H                  0.76176530   -1.26928217    0.00000000
 H                 -0.91673236   -1.36926867    0.00000000
 *
#If you have anything to be put at the end of the input file, write it here. This part is especially useful for ORCA: you can add anything related to your keywords here.
*tail1
#-C -H 0
#6-31G(d)
#****
*
*tail2
*

#This subset controls the constraints. R 1 2 1.0 means to fix distance between atom 1 and 2 (start from 1) to be 1.0 angstrom.
*constr
#R 1 2 1.0
#A 1 2 3 100.0 # to fix angle 1-2-3 to be 100 degree
#S R 1 2 1.0 10 0.1 # to run a scan of R(1,2) starting from 1.0 angstrom, with 10 steps of 0.1 angstrom
#S R 2 3 1.5 10 0.1 # you can at most set a 2D-scan
*
```
3. If the input file is called inp, then simply run `python3 kst48.py inp`. The output will be printed to the screen.
You will see the convergence of each step. After the MECP is converged, you will find its input and output files at current folder.

Since Oct. 2023, the geometry can also be defined by the following way, using an external link:
*geom
@a.log # Gaussian .log, .gjf, and .xyz files are supported.
*
It will read the last geometry that appears in a.log, and use to be the the initial geometry.
The atom fixation can be also defined, as shown in the input_example.txt file.

# Modes
There are several modes you can choose:
1. normal
  No special treatment.
2. stable
  Sometimes you might concern whether you are using stable wavefunctions in the MECP locating procedure. By setting mode=stable, KST48 will automatically run a wavefunction stability calculation of the initial geometry, and the so-generated wavefunction will be read for the following optimization.
  Note: please explicitly write UKS when you are using ORCA with the stable mode, to calculate a singlet state.
3. read
  If you have already had the wavefunction file (.chk for Gaussian or .gbw for ORCA), you could put them together with kst48.py, named as a.chk and b.chk (or .gbw for ORCA) respectively. By setting mode=read, KST48 will read them and check the stability, then do the optimization.
4. inter_read
  In some very hard cases, a stable wavefunction may not be correct. For example, for some molecule, you can find a stable RHF wavefunction for its singlet state, but there is a UHF wavefunction significantly lower in energy, and only can be obtained by SCF reading the triplet wavefunction (together with careful convergence controlling, such as guess=mix or even scf=vshift=-1000 in Gaussian). By setting mode=inter_read, state B will firstly be calculated in the first step, and then state A reads its wavefunction. Stability will be automatically checked. It is your work to write any convergence controlling keywords.
5. noread
  In normal mode, each step in the optimization reads the wavefunction from the previous step. In noread mode, no wavefunction is read.

# BAGEL Support
Since Feb. 2022, interface to BAGEL has been added to KST48. In order to invoke BAGEL, you need to set three options in the input file:
```
program = bagel  
bagel_comm = mpirun -np 36 /opt/bagel/bin/BAGEL
bagel_model = model.inp 
state1 = 0 #only set it for the multireference calculation using BAGEL
state2 = 1 #only set it for the multireference calculation using BAGEL
```
As you see, now a input template (here named model.inp) is required. Necessary keywords for a force calculation in BAGEL should be properly set in this file, and leave the geometry part as \*geometry\*. Then KST48 will automatically change the spin multiplicity and "target" option according to your mult1, mult2, state1 and state2. An example model.inp is attached along with the code (example_bagel_model_file.inp).
(The old version has a bug when reading CASPT2 energy. It has been fixed since 2023Oct.)

# xTB Support

xTB can be used for spin-state crossing searches. Set

```
program = xtb
xtb_comm = /opt/xtb/bin/xtb
kwd1 = --gbsa h2o
kwd2 = --gbsa h2o
```

`kwd1` and `kwd2` are passed to the xTB command line as additional options.
Do not put `--chrg` or `--uhf` there; KST48 adds them from `charge`, `mult1`
and `mult2`. xTB is always run with `--grad`, and the resulting `.engrad` file
is read in the same way as an ORCA gradient. There is no wavefunction file to
read, so the run mode is forced to `normal`. The default convergence thresholds
may be tighter than the xTB energy/gradient noise; loosen them if necessary.

# Excited-State Tracking

For TD-DFT calculations the order of the excited states can change during the
optimization. Set

```
track_td = true
td_track_mode = coefficient   # coefficient (default) or nto
multiwfn_comm = /path/to/Multiwfn_noGUI   # only for nto mode
formchk_comm = formchk                    # only for nto mode
```

and make sure the TD keywords contain enough states and the root:
Gaussian `td=(nstates=N,root=k)`, ORCA `%tddft nroots N iroot k end`. For
Gaussian, KST48 first runs a vertical TD-DFT calculation at the current
geometry, compares the excited-state coefficients (`occ -> virt` amplitudes)
with the target state from the previous geometry, and then runs the force job
with the selected root. This avoids using a stale root at a crossing. ORCA
uses the same coefficient comparison on the TD-DFT output.

`td_track_mode = nto` uses Multiwfn to generate the NTO hole/electron orbitals
for each candidate state and compares their overlaps with the previous target.

The state-tracking idea is adapted from the author's other program KirariNTO
(https://github.com/RimoAccelerator/KirariNto). KirariNTO uses PySCF's
optimizer and Multiwfn NTOs; KST48 only borrows the state-tracking logic
(compare each candidate state with the previous target and choose the largest
overlap) and keeps KST48's own MECP/GDIIS optimizer. The `coefficient` mode
compares CIS amplitudes; the `nto` mode uses Multiwfn NTOs as in KirariNTO.
For Gaussian, NTO mode needs `multiwfn_comm` and a working `formchk_comm`; for
ORCA it needs `multiwfn_comm` and `orca2mkl_comm`. The default `coefficient`
mode does not need Multiwfn.

Only regular TD-DFT is tracked; SF-TDDFT and CASSCF are skipped. For ORCA, NTO
tracking is currently intended for the singlet TD manifold; use coefficient
mode when tracking a separate triplet manifold.

# Gaussian ONIOM Support
In ths 2023Oct version, the ONIOM calculation in Gaussian is supported. In order to use this feature, please set the following options:
```
isONIOM = true # if you are using the ONIOM feature of Gaussian, set this true.
chargeAndMultForONIOM1 = 0 1 0 1 0 1 0 1 0 1 0 1 #only useful for ONIOM calculation
chargeAndMultForONIOM2 = 0 1 0 1 0 1 0 3 0 3 0 3 #only useful for ONIOM calculation
```
Once isONIOM is set to be true, KST48 will not read the charge, mult1 and mult2 options, and turns to the chargeAndMultForONIOM1 and chargeAndMultForONIOM2 instead. In the geometry section, the cartesian coordinates with the layer info should be given in the following format:   C        2.02254521   -0.36259181   -0.01365118 M H 8. 
(Note that it is different from a standard ONIOM input generated by GaussView, which might be  C     **0**   2.02254521   -0.36259181   -0.01365118 M H 8 ).
**External geometry file is not supported for ONIOM.**
Also do not forget to contain the connectivity information in the tail1 and tail2 section.


# Structure Interpolation
Since Jun. 2022, an **experimental** feature has been added to do an interpolation between two structures. In some cases, this could aid you on finding a good guess for the MECP between two structures. By using this feature, set the "\*LST1" and "\*LST2" part in the input file. Put the geometries like this:
```
*lst1
 C                 -2.05168000   -3.89619700   -2.03479500
...
*
*lst2
 C                 -4.08538500    4.08668300   -0.76532000
...
*
```
Once "lst" part is detected, KST48 will ask you how many intermediate structures you are going to use for interpolation. The two geometries will be aligned, and the linear interpolation will be performed to generate several intermediate structures between lst1 and lst2. At present, only Gaussian is supported. Once the intermediate structures are approved, KST48 will invoke Gaussian to calculate the energies of both states for each structure, and give a list of energies as the output. You can use the one with minimal A-B energy difference as an initial guess for crossing point locating.

# Fix-DE Method
Since the **2024**Oct version (kst48_2024Oct.py), a new feature named "Fix-DE" has been added. It does not optimize an MECP; instead, it locates the lowest-energy structure for state A, while its energy difference between state B is constrained to be the value set by *fix_dE* option. This feature is achieve by optimizing the following function, which is a Lagrangian multiplier method:

$E_1 + \lambda (E_1 - E_2 - E_{target})$

It is especially useful for searching for a structure with an IP or EA exactly controlled, or the lowest-energy structure with a given excitation energy. An example is shown in tutorial.

# Optimizer Options

The default optimizer is the hybrid PSB/GDIIS scheme (`opt_method = hybrid`),
with a step scale of 1 for the three BFGS pre-steps. The parameters can be
changed in the input file:

```
opt_method = hybrid            # hybrid (default), pure (BFGS only), gdiis (GDIIS only)
initial_hessian_scale = 1.0    # B0 = scale * I
hybrid_pre_updater = psb       # psb (default) or bfgs
hybrid_pre_step_scale = 1.0    # step scaling for the hybrid pre-steps
bfgs_step_scale = 1.0          # extra scaling of the pure-BFGS step
```

The hybrid/GDIIS path keeps the PSB update and the GDIIS history handling that
were tuned for MECP searches. The `pure` path uses a standard BFGS update. A
converged MECP is recognised before the first step, so a restart from a
converged geometry does not move away and re-converge.

# Convergence Speed

Different optimizers have different strengths. The default hybrid optimizer is
usually recommended. Convergence speeds for selected systems are listed below.

| System | pure BFGS | pure GDIIS | hybrid (PSB+GDIIS) |
|---|---:|---:|---:|
| CH2 S0/T1 (Gaussian) | 90 | 6 | 6 |
| CH2 SF-TDDFT S0/T1 (ORCA) | fail | 9 | 8 |
| CH2 CASSCF S0/S1 (ORCA) | 15 | 15 | 21 |
| H2CO S0/T1 | 9 | 6 | 6 |
| C2H4 S0/T1 | 14 | 11 | 13 |
| FeO ^3/^5 | 8 | 19 | 15 |
| C4H4 S0/T1 | 11 | 10 | 8 |
| C6H5+ S/T | 10 | 10 | 10 |
| Fe(NH2)2 ^5/^3 | not converged (57) | 28 | 10 |

# KST48Freq Module

KST48Freq is a submodule for vibrational analysis of a crossing point.

The vibrational analysis is only reliable when the structure is a stationary
point. A converged MECP is not a stationary point on the full 3N-6 surface, but
it is a minimum in the 3N-7 dimensional subspace obtained by projecting out the
crossing direction. KST48Freq builds the effective Hessian

$\boldsymbol{H}_{eff}=(1-\lambda)\boldsymbol{H}_1+\lambda \boldsymbol{H}_2$,
$\lambda=|\boldsymbol{g}_1|/(|\boldsymbol{g}_1-\boldsymbol{g}_2|)$,

mass-weights it, and projects out the crossing direction and the translation
and rotation modes before diagonalisation. The output contains the 3N-7
frequencies and normal modes.

The module has two modes and is run interactively:

```
python3 kst48_freq.py
```

In mode 1 it makes the frequency input files. It reads the KST48 input file
and a converged geometry, and writes `freq_A.gjf`/`freq_B.gjf` for Gaussian or
`freq_A.inp`/`freq_B.inp` for ORCA. The method, TD keywords, charge,
multiplicity and tail sections are taken from the KST48 input. Gaussian jobs
use `freq guess=read` with `a.chk`/`b.chk`; ORCA jobs use `freq engrad moread`
with `a.gbw`/`b.gbw`. The geometry may be an `.xyz` file (the last frame is
used), a Gaussian `.log` or `.gjf`, or an ORCA `.out`; the default is
`converged_cp.xyz`. The geometry inside the KST48 input is deliberately not
accepted, because it is usually not the converged MECP. The script only writes
the input files and does not run them.

In mode 2 it post-processes the two frequency calculations. Gaussian `.fchk`
and `#p freq` `.log` files are supported, as well as ORCA `.out`/`.hess`
pairs. The output is a complete Gaussian log (`kst48_freq.log` and
`kst48_freq.out`) or a complete ORCA output (`kst48_freq.out`), written in the
format expected by GaussView, Shermo and GoodVibes. No frequency log template
is needed. The files can be used directly for thermochemical analysis.

The Gaussian `.fchk` must come from a frequency job. A single-point or
optimization fchk has no `Cartesian Force Constants` and is rejected. Both
states must be frequency jobs at the same converged MECP geometry.

For Gaussian, run the two frequency jobs first and convert the checkpoints:

```
formchk a.chk freq_A.fchk
formchk b.chk freq_B.fchk
```

Then give `freq_A.fchk` and `freq_B.fchk` to mode 2. Do not pass an old
`a.fchk`/`b.fchk` left from another calculation. For each `.fchk`, mode 2
checks against the companion Gaussian log (`freq_A.log`/`freq_B.log` or the
same-stem `.log`) for geometry, energy and route consistency, and reports an
error if they do not match. For ORCA, give the two `.out` files; the
corresponding `.hess` files must be in the same directory.

# Tutorial
Several tutorials are collected in [KST48 Tutorial.pdf](https://github.com/RimoAccelerator/KST48/blob/main/KST48%20Tutorial.pdf) and [Tutorial Fix_DE Method.pdf](https://github.com/RimoAccelerator/KST48/blob/main/Tutorial%20Fix_DE%20Method.pdf). A bilingual index of the example inputs is in [Tutorials](Tutorials/README.md). Some typical applications are included:


+ Singlet-triplet MECP for transition metal complex
+ S1-T1 MECP of a TADF molecule
+ Gaussian ONIOM Calculation: S1/T1 MECP of Styrene in Explicit DCM
+ ORCA CASSCF: S0/S1 crossing point of CH2
+ ORCA SF-TDDFT: S-T crossing point for CH2
+ xTB: singlet/triplet MECP of a 44-atom Co pincer complex
+ Fix DE Method


# Citation
Any use of this code MUST cite this Github Page (https://github.com/RimoAccelerator/KST48/), and it is encouraged to cite the author's first article using KST48. The citation is listed as the following:

1. Y. Ma, A. A. Hussein, ChemistrySelect 2022, 7, e202202354.

2. Yumiao Ma.  KST48: A Powerful Tool for MECP locating. https://github.com/RimoAccelerator/KST48, accessed on xxxx.xx.xx

The citation will be updated once KST48 is published in a journal or as preprint.

# Bug Report
You are welcomed to report any bug or problems to ymma@bsj-institute.top.



---

<a id="chinese"></a>

# KST48：一个强大的 MECP 搜索工具

KST48 是一个纯 Python 编写的 Minimum Energy Crossing Point（MECP，最小能量交叉点）搜索程序，算法来自 Bearpark、Robb 和 Schlegel 1994 年的工作（Chemical Physics Letters, **1994**, 223(3): 269-274）。Harvey 在 1998 年给出了该算法的早期实现（Theoretical Chemistry Accounts, **1998**, 99(2): 95-99），至今仍是最常用的 MECP 程序之一。Harvey 的 Fortran 版 MECP 程序与 Gaussian 配合：调用 Gaussian 计算两个态的力和能量，再用 BFGS 最小化，从初始几何出发找到 MECP。

KST48 希望把这件事做得更简单、更容易扩展：准备流程大大简化，优化基于 GDIIS，整体效率与 Harvey 的程序相当。除了用基态 DFT 搜索不同自旋态之间的交叉点，KST48 也支持 TD-DFT 激发态之间的交叉，以及任何能提供梯度的量子化学程序。

除了无约束的 MECP 搜索，KST48 还支持固定键长或键角的约束优化，以及在满足 E1=E2 的 3N-7 维空间中做一维或二维扫描。

![logo](https://github.com/RimoAccelerator/KST48/blob/main/logo_KST48.png)

# 运行环境

Python 3

Numpy
（KST48 最初基于 Numpy 1.19.3 编写，但只用了 Python 和 Numpy 很基础的功能，一般版本都能运行。）

一个量子化学程序（目前支持 Gaussian、BAGEL 和 ORCA，以及 xTB）

# 使用方法

1. 把 `kst48.py` 放到任意目录。程序会自动创建 `JOBS` 文件夹，任务文件都放在里面。
2. 准备一个输入文件：

```
# 这一部分是必需的，用来控制量化计算。
nprocs = 8 # 核数
mem = 8GB # 内存；如果使用 ORCA，请改成 maxcore 的值
method = wb97xd def2sv # 关键词行，会原样写进任务文件。不要写 guess=mix 或 stable=opt，程序会自动加
td1 =  # 态 A 的 TD-DFT 关键词（仅 Gaussian；ORCA 请写在 tail 部分）
td2 = # 态 B 的 TD-DFT 关键词（仅 Gaussian；ORCA 请写在 tail 部分）
mp2 = false # Gaussian 的 MP2 或双杂化计算设为 true
charge = 0
mult1 = 1 # 态 A 的自旋多重度
mult2 = 3 # 态 B 的自旋多重度
mode = stable # normal; stable; read; inter_read; noread

# 这一部分是可选的，控制收敛阈值和 GDIIS 的细节。下面是默认值。
dE_thresh = 0.000050
rms_thresh = 0.0025
max_dis_thresh = 0.004
max_g_thresh = 0.0007
rms_g_thresh = 0.0005
max_steps = 100
max_step_size = 0.1
reduced_factor = 0.5 # 当 rms_gradient 接近收敛时，GDIIS 步长乘以这个因子

# 这一部分控制使用哪个程序，以及如何调用
program = gaussian  # gaussian, orca, xtb, bagel
gau_comm = 'g16'
orca_comm = '/opt/orca5/orca'
xtb_comm = 'xtb'

# 在 *geom 和 * 之间写初始几何的笛卡尔坐标（单位：埃）
*geom
 C                 -0.03266394   -2.07149616    0.00000000
 H                  0.76176530   -1.26928217    0.00000000
 H                 -0.91673236   -1.36926867    0.00000000
 *
# 如果有什么内容需要放在输入文件末尾，写在这里。这个部分对 ORCA 特别有用：可以把与关键词相关的内容都写进来。
*tail1
#-C -H 0
#6-31G(d)
#****
*
*tail2
*

# 这一部分控制约束。R 1 2 1.0 表示把原子 1 和 2 的距离固定为 1.0 埃（原子编号从 1 开始）。
*constr
#R 1 2 1.0
#A 1 2 3 100.0 # 把 1-2-3 的键角固定为 100 度
#S R 1 2 1.0 10 0.1 # 对 R(1,2) 做扫描，从 1.0 埃开始，10 步，每步 0.1 埃
#S R 2 3 1.5 10 0.1 # 最多可以设置二维扫描
*
```

3. 如果输入文件叫 `inp`，直接运行 `python3 kst48.py inp`。收敛过程会打印到屏幕上；MECP 收敛后，当前目录下会有对应的输入和输出文件，以及 `converged_cp.xyz`。

从 2023 年 10 月起，也可以用外部文件提供几何：

```
*geom
@a.log # 支持 Gaussian 的 .log、.gjf 和 .xyz 文件
*
```

程序会读取 `a.log` 中最后出现的几何作为初始结构。原子固定也可以按 `input_example.txt` 里的写法设置。

# 运行模式

1. `normal`
   不做特殊处理。

2. `stable`
   有时需要确认 MECP 搜索过程中使用的是稳定的波函数。设置 `mode=stable` 后，KST48 会先对初始几何做波函数稳定性检查，然后用得到的波函数继续优化。
   注意：用 ORCA 做单重态的 stable 计算时，请显式写 `UKS`。

3. `read`
   如果已经有波函数文件（Gaussian 的 `.chk` 或 ORCA 的 `.gbw`），可以把它们和 `kst48.py` 放在一起，分别命名为 `a.chk`/`b.chk` 或 `a.gbw`/`b.gbw`。设置 `mode=read` 后，KST48 会读取这些波函数并检查稳定性，然后开始优化。

4. `inter_read`
   有些困难体系里，稳定的波函数不一定是对的。例如某个分子的单重态可以找到稳定的 RHF 波函数，但还有能量明显更低的 UHF 解，只有读取三重态波函数才能得到（同时可能需要 `guess=mix`，甚至 `scf=vshift=-1000` 之类的收敛控制）。设置 `mode=inter_read` 后，第一步会先计算态 B，然后态 A 读取它的波函数；稳定性仍会自动检查。收敛控制关键词需要你自己写在输入里。

5. `noread`
   在 normal 模式下，每一步都会读取上一步的波函数。`noread` 模式不读取任何波函数。

# BAGEL 支持

从 2022 年 2 月起，KST48 支持 BAGEL。使用时在输入文件里设置：

```
program = bagel
bagel_comm = mpirun -np 36 /opt/bagel/bin/BAGEL
bagel_model = model.inp
state1 = 0 # 仅在 BAGEL 的多参考计算中使用
state2 = 1 # 仅在 BAGEL 的多参考计算中使用
```

这时需要一个输入模板（例如 `model.inp`）。在模板里写好 BAGEL 力计算所需的关键词，几何部分保留为 `*geometry*`。KST48 会根据 `mult1`、`mult2`、`state1` 和 `state2` 自动修改自旋多重度和 `target`。代码目录里附了一个示例 `example_bagel_model_file.inp`。
（旧版本读取 CASPT2 能量时有 bug，2023 年 10 月以后已修复。）

# xTB 支持

xTB 可以用来搜索不同自旋态之间的交叉点。设置：

```
program = xtb
xtb_comm = /opt/xtb/bin/xtb
kwd1 = --gbsa h2o
kwd2 = --gbsa h2o
```

`kwd1` 和 `kwd2` 会作为附加选项传给 xTB 命令行。不要把 `--chrg` 或 `--uhf` 写进去，KST48 会根据 `charge`、`mult1` 和 `mult2` 自动添加。xTB 每次都会带 `--grad` 运行，生成的 `.engrad` 文件按 ORCA 梯度的方式读取。xTB 没有波函数文件可读，所以运行模式会强制为 `normal`。默认收敛阈值可能比 xTB 的能量/梯度噪声更严格，必要时请适当放宽。

# 激发态追踪

TD-DFT 计算中，激发态的能级顺序可能在优化过程中发生变化。设置：

```
track_td = true
td_track_mode = coefficient   # coefficient（默认）或 nto
multiwfn_comm = /path/to/Multiwfn_noGUI   # 仅 nto 模式需要
formchk_comm = formchk                    # 仅 nto 模式需要
```

并确保 TD 关键词里写了足够多的态和 root：Gaussian 用 `td=(nstates=N,root=k)`，ORCA 用 `%tddft nroots N iroot k end`。Gaussian 的计算流程是：先在当前几何做一次 vertical TD-DFT，比较各候选态与上一步目标态的 `occ -> virt` 系数，选出 root，再做 force 计算。这样可以避免在交叉点继续使用旧的 root。ORCA 则在 TD-DFT 输出上做同样的系数比较。

`td_track_mode = nto` 会用 Multiwfn 生成各候选态的 NTO hole/electron，并比较它们与上一步目标态的重叠。

激发态追踪的思路来自作者的另一款程序 KirariNTO（https://github.com/RimoAccelerator/KirariNto）。KirariNTO 使用 PySCF 的优化器和 Multiwfn 的 NTO；KST48 只借用“把每个候选态与上一步目标态比较、取重叠最大者”这一跟踪逻辑，优化器仍然是 KST48 自己的 MECP/GDIIS。`coefficient` 模式比较 CIS 系数，`nto` 模式使用 Multiwfn 的 NTO。Gaussian 的 NTO 模式需要 `multiwfn_comm` 和可用的 `formchk_comm`；ORCA 需要 `multiwfn_comm` 和 `orca2mkl_comm`。默认的 `coefficient` 模式不需要 Multiwfn。

目前只追踪普通 TD-DFT，SF-TDDFT 和 CASSCF 会跳过。ORCA 的 NTO 模式目前主要针对单重态 TD 流形；如果要追踪单独的三重态流形，请使用 coefficient 模式。

# Gaussian ONIOM 支持

2023 年 10 月版开始支持 Gaussian 的 ONIOM。使用时设置：

```
isONIOM = true # 如果使用 Gaussian 的 ONIOM 功能，设为 true
chargeAndMultForONIOM1 = 0 1 0 1 0 1 0 1 0 1 0 1 # 仅 ONIOM 使用
chargeAndMultForONIOM2 = 0 1 0 1 0 1 0 3 0 3 0 3 # 仅 ONIOM 使用
```

设置 `isONIOM = true` 后，KST48 不再读取 `charge`、`mult1` 和 `mult2`，而使用 `chargeAndMultForONIOM1` 和 `chargeAndMultForONIOM2`。几何部分需要带分层信息，格式如下：

```
C        2.02254521   -0.36259181   -0.01365118 M H 8.
```

注意这与 GaussView 生成的标准 ONIOM 输入略有不同；GaussView 的写法可能带 `**0**`。

**ONIOM 不支持外部几何文件。** 另外不要忘记在 `tail1` 和 `tail2` 里写连接信息。

# 结构插值

2022 年 6 月起加入了一个**实验性**功能：在两个结构之间做插值，用来给 MECP 搜索一个更好的初始猜测。使用时在输入文件里加上 `*LST1` 和 `*LST2`：

```
*lst1
 C                 -2.05168000   -3.89619700   -2.03479500
...
*
*lst2
 C                 -4.08538500    4.08668300   -0.76532000
...
*
```

检测到 `lst` 部分后，KST48 会询问要插值多少个中间结构。两个几何会先对齐，再做线性插值。目前只支持 Gaussian。确认中间结构后，KST48 会调用 Gaussian 计算每个结构两个态的能量，并输出能量列表。可以选择 A-B 能量差最小的结构作为 MECP 搜索的初始猜测。

# Fix-DE 方法

从 **2024** 年 10 月版（`kst48_2024Oct.py`）开始，加入了 Fix-DE 功能。它不优化 MECP，而是在固定态 A 与态 B 能量差（由 `fix_dE` 指定）的条件下，寻找态 A 的最低能量结构。实现方式是优化下面的拉格朗日函数：

$E_1 + \lambda (E_1 - E_2 - E_{target})$

它特别适合寻找具有指定 IP、EA 或指定激发能的最低能量结构。教程里有示例。

# 优化器选项

默认优化器是 hybrid PSB/GDIIS（`opt_method = hybrid`），前三步 BFGS 的步长缩放为 1。可以在输入文件里修改：

```
opt_method = hybrid            # hybrid（默认）、pure（仅 BFGS）、gdiis（仅 GDIIS）
initial_hessian_scale = 1.0    # B0 = scale * I
hybrid_pre_updater = psb       # psb（默认）或 bfgs
hybrid_pre_step_scale = 1.0    # hybrid 前期步长缩放
bfgs_step_scale = 1.0          # pure BFGS 的额外步长缩放
```

hybrid/GDIIS 路径保留了为 MECP 搜索调过的 PSB 更新和 GDIIS 历史处理；`pure` 路径使用标准 BFGS 更新。收敛的 MECP 会在第一步之前检查，因此从已收敛结构重新开始时不会先走一步再重新收敛。

# 收敛速度

不同收敛算法强度不同，通常推荐使用默认的 hybrid 收敛器，以下为部分体系的收敛速度。

| 体系 | pure BFGS | pure GDIIS | hybrid (PSB+GDIIS) |
|---|---:|---:|---:|
| CH2 S0/T1（Gaussian） | 90 | 6 | 6 |
| CH2 SF-TDDFT S0/T1（ORCA） | fail | 9 | 8 |
| CH2 CASSCF S0/S1（ORCA） | 15 | 15 | 21 |
| H2CO S0/T1 | 9 | 6 | 6 |
| C2H4 S0/T1 | 14 | 11 | 13 |
| FeO ^3/^5 | 8 | 19 | 15 |
| C4H4 S0/T1 | 11 | 10 | 8 |
| C6H5+ S/T | 10 | 10 | 10 |
| Fe(NH2)2 ^5/^3 | 未收敛（57） | 28 | 10 |

# KST48Freq 模块

KST48Freq 是用于交叉点振动分析的子模块。

振动分析只有在结构是驻点时才可靠。收敛的 MECP 在完整的 3N-6 面上不是驻点，但在投影掉交叉方向后的 3N-7 维子空间里是最小点。KST48Freq 构造有效 Hessian：

$\boldsymbol{H}_{eff}=(1-\lambda)\boldsymbol{H}_1+\lambda \boldsymbol{H}_2$,
$\lambda=|\boldsymbol{g}_1|/(|\boldsymbol{g}_1-\boldsymbol{g}_2|)$,

做质量加权，并投影掉交叉方向以及平动、转动模式，然后对角化。输出包含 3N-7 个频率和简正模式。

模块有两个模式，运行方式：

```
python3 kst48_freq.py
```

模式 1 生成频率输入文件。它读取 KST48 输入文件和收敛几何，写出 Gaussian 的 `freq_A.gjf`/`freq_B.gjf` 或 ORCA 的 `freq_A.inp`/`freq_B.inp`。方法、TD 关键词、电荷、多重度和 tail 部分都来自 KST48 输入。Gaussian 用 `freq guess=read` 和 `a.chk`/`b.chk`；ORCA 用 `freq engrad moread` 和 `a.gbw`/`b.gbw`。几何文件可以是 `.xyz`（使用最后一帧）、Gaussian `.log` 或 `.gjf`，或 ORCA `.out`；默认是 `converged_cp.xyz`。程序**有意不接受** KST48 输入文件里的几何，因为它通常不是收敛的 MECP。脚本只写输入文件，不运行计算。

模式 2 对两个频率计算做后处理。支持 Gaussian `.fchk` 和 `#p freq` 的 `.log`，以及 ORCA `.out`/`.hess`。输出是完整的 Gaussian log（`kst48_freq.log` 和 `kst48_freq.out`）或完整的 ORCA 输出（`kst48_freq.out`），格式可以被 GaussView、Shermo 和 GoodVibes 直接读取，不需要用户提供频率 log 模板。输出文件可以直接拿去做热化学分析。

Gaussian 的 `.fchk` 必须来自频率任务。单点或优化任务的 fchk 没有 `Cartesian Force Constants`，程序会拒绝并给出提示。两个态必须是在同一个收敛 MECP 几何上做的频率任务。

Gaussian 先运行两个频率任务，然后转换 checkpoint：

```
formchk a.chk freq_A.fchk
formchk b.chk freq_B.fchk
```

再把 `freq_A.fchk` 和 `freq_B.fchk` 交给模式 2。不要传入其他计算遗留的旧 `a.fchk`/`b.fchk`。模式 2 会把每个 `.fchk` 与对应的 Gaussian 日志（`freq_A.log`/`freq_B.log` 或同名 `.log`）比较几何、能量和 route，若不一致会报错。ORCA 则给出两个 `.out` 文件；对应的 `.hess` 必须放在同一目录下。

# 教程

教程收录在 [KST48 Tutorial.pdf](https://github.com/RimoAccelerator/KST48/blob/main/KST48%20Tutorial.pdf) 和 [Tutorial Fix_DE Method.pdf](https://github.com/RimoAccelerator/KST48/blob/main/Tutorial%20Fix_DE%20Method.pdf)。双语教程索引见 [Tutorials](Tutorials/README_CN.md)。内容包括：

+ 过渡金属配合物的单重态-三重态 MECP
+ TADF 分子的 S1-T1 MECP
+ Gaussian ONIOM：DCM 中苯乙烯的 S1/T1 MECP
+ ORCA CASSCF：CH2 的 S0/S1 交叉点
+ ORCA SF-TDDFT：CH2 的 S-T 交叉点
+ xTB：44 原子 Co pincer 配合物的单重态/三重态 MECP
+ Fix-DE 方法

# 引用

使用本代码必须引用本 Github 页面（https://github.com/RimoAccelerator/KST48/），也鼓励引用作者使用 KST48 的第一篇文章：

1. Y. Ma, A. A. Hussein, ChemistrySelect 2022, 7, e202202354.

2. Yumiao Ma.  KST48: A Powerful Tool for MECP locating. https://github.com/RimoAccelerator/KST48, accessed on xxxx.xx.xx

KST48 正式发表后，引用信息会更新。

# Bug 反馈

欢迎把 bug 或问题发到 ymma@bsj-institute.top。
