# 六自由度机械臂 CTC 插值尖峰复现

这个例子对应主文档第 4.7 节。

它故意用同一组 waypoint 跑两条轨迹:

- `linear`: 位置曲线看起来能跟踪,但速度阶梯跳变,加速度在 waypoint 处出现尖峰;
- `spline`: 位置跟踪几乎不变,但加速度更平滑,力矩尖峰消失。

这个例子要说明的不是控制器调参,而是验证层级:

```text
位置跟踪看起来正常
→ 检查力矩曲线发现周期尖峰
→ 尖峰频率对应 waypoint 间距
→ 根因落在轨迹插值,不是控制器
```

## 运行

在 MATLAB 里运行:

```matlab
run_ctc_interp_demo
```

脚本只用基础 MATLAB 函数,不依赖 Robotics Toolbox。

输出在 `figures/`:

- `ctc_linear_vs_spline.png`: 位置跟踪和关节力矩对比;
- `ctc_reference_derivatives.png`: `q / qd / qdd` 对比;
- `ctc_torque_zoom.png`: waypoint 附近力矩尖峰局部放大;
- `stats.txt`: J3 力矩峰值和位置 RMSE。

当前示例结果:

```text
Joint 3 torque peak, linear: 11.3578 Nm
Joint 3 torque peak, spline: 2.0878 Nm
Peak ratio, linear/spline: 5.44
Joint 3 position RMSE, linear: 0.001260 rad
Joint 3 position RMSE, spline: 0.001277 rad
```

结论:两条曲线的位置误差几乎一样,但 `linear` 的力矩峰值约为 `spline` 的 5.44 倍。只看位置会误判仿真通过,力矩曲线才暴露了上游轨迹表示问题。

## 图

![linear vs spline](figures/ctc_linear_vs_spline.png)

![reference derivatives](figures/ctc_reference_derivatives.png)
