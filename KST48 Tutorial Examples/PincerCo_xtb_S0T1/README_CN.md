[English](README.md) | [简体中文](README_CN.md)

# xTB 下的 PincerCo 单重态/三重态 MECP

这个例子用 `PincerCo.log` 中的 44 原子 Co pincer 配合物测试 xTB 接口。初始几何是优化好的单重态结构。

输入中的关键设置：

```
program = xtb
xtb_comm = /opt/xtb/bin/xtb
charge = 0
mult1 = 1
mult2 = 3
opt_method = pure
initial_hessian_scale = 0.5
max_step_size = 0.2
max_steps = 300
```

针对 xTB，收敛阈值做了放宽：

```
dE_thresh = 0.005
rms_g_thresh = 0.002
max_g_thresh = 0.003
rms_thresh = 0.005
max_dis_thresh = 0.01
```

运行方式：

```
python3 kst48.py inp
```

在 xTB 6.8.0（GFN2-xTB）下，使用 pure BFGS（`initial_hessian_scale = 0.5`）时，MECP 在 77 步收敛。收敛几何保存在 `converged_cp.xyz` 中（E_A = -71.0849187924 Eh，E_B = -71.0822524574 Eh，dE = -0.072555 eV）。

同一组阈值和 `max_step_size` 下的优化器对比：

| 方法 | 步数 |
|---|---:|
| pure BFGS, s=0.5 | 77 |
| pure BFGS, s=1 | 115 |
| hybrid PSB+GDIIS, 前期 s=15 | 144 |
| hybrid PSB+GDIIS, 前期 s=1 | 163 |
| hybrid BFGS+GDIIS, s=1 或 15 | 未收敛（301） |
| pure GDIIS | 未收敛（301） |

默认的 `max_step_size = 0.1` 对这条比较柔性的 44 原子配合物太小，所以这里用 0.2。默认 KST48 阈值对 xTB 也偏严，因此使用了上面的值。hybrid 通常是更稳妥的选择，但在这个较大的 xTB 体系上，pure BFGS 配一个较软的初始 Hessian 明显更快。

这个目录里的文件与其他教程示例一致：

* `inp` —— 本案例使用的 KST48 输入（pure BFGS，s=0.5）
* `PincerCo.log` —— 作为几何来源的原始 Gaussian log
* `kst48.py`、`kst48.out` —— 程序及屏幕输出（77 步）
* `JOBS/` —— 所有步的输入和输出
* `77_A.xyz`、`77_B.xyz`、`77_A.log`、`77_B.log`、`77_A.engrad`、
  `77_B.engrad`、`77.xyz` —— 收敛步对应的文件
* `xtbrestart` —— 收敛步的 xTB restart 文件
* `converged_cp.xyz` —— 收敛的 MECP 几何
