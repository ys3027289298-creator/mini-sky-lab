# rainbow

主虹的笛卡尔偏折角，以及由此定出的绘制参数。

入射角 `i`、折射角 `r`（`sin i = n sin r`）、一次内反射：

```
D(i) = 180 + 2i - 4r(i)
dD/di = 0  ->  cos^2 i = (n^2 - 1) / 3
```

`D` 在 `i_c` 处取极小，光线在 `D_min` 附近堆积，所以环半径是 `180 - D_min`，环心在太阳的**反方向**（反日点）。水的 `n ≈ 4/3` 给出 `D_min ≈ 138°`、半径 `≈ 42°`。红光的 `n` 小，`D_min` 大，半径大，于是**红在外、紫在内**。

`make test` 跑自检并打印 `d_min_deg / radius_red_deg / radius_violet_deg / band_width_deg`。
