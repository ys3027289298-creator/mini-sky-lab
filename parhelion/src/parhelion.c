
/* parhelion: 幻日（22 度日晕两侧的亮斑）的几何光学模型。
 *
 * 物理图像：高空的六边形片状冰晶，六角柱轴近似竖直、两个底面近似水平。
 * 阳光从一个侧面进入、转过 60 度楔角后从相邻侧面射出（两次折射，不是反射；
 * 纯镜面反射只给出太阳本身）。对随机绕竖直轴自转的晶体，最小偏角处形成
 * 焦散，于是在太阳两侧同一高度各聚出一个亮斑。
 *
 * 约定：y 向上，太阳在方位 0，太阳高度角 h（仰角，度）。
 * 倾角 theta：晶体六棱柱轴偏离竖直方向的角度（度）。
 * 偏角 delta：出射光相对入射光的偏转，取天球上的大圆距离（度）。
 * 同时给出方位偏角 d_az，两者由球面几何精确互换。 */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* 冰在可见光波段的折射率（550nm 附近）。红光偏小、蓝光偏大，见末尾色散测试。 */
#define N_ICE 1.31
#define WEDGE_DEG 60.0          /* 相邻侧面法线夹 120 度，楔角 60 度 */
#define PHI_STEPS 2880          /* 晶体自转扫描精度：步长 0.125 度 */

typedef struct { double x, y, z; } V3;

static double d2r(double d) { return d * M_PI / 180.0; }
static double r2d(double r) { return r * 180.0 / M_PI; }

static V3 vadd(V3 a, V3 b) { return (V3){a.x+b.x, a.y+b.y, a.z+b.z}; }
static V3 vscale(V3 a, double s) { return (V3){s*a.x, s*a.y, s*a.z}; }
static double vdot(V3 a, V3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static V3 vcross(V3 a, V3 b) {
    return (V3){a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}
static V3 vnorm(V3 a) {
    double l = sqrt(vdot(a, a));
    return (V3){a.x/l, a.y/l, a.z/l};
}
/* Rodrigues 旋转：把向量 v 绕单位轴 axis 转 ang 弧度 */
static V3 vrot(V3 axis, double ang, V3 v) {
    double c = cos(ang), s = sin(ang), d = vdot(axis, v);
    V3 cr = vcross(axis, v);
    return vadd(vadd(vscale(v, c), vscale(cr, s)), vscale(axis, (1.0-c)*d));
}

/* 矢量形式的折射定律。nhat 指向入射介质一侧（即对着入射光），
 * eta = n_入射 / n_出射。返回 0 成功；-1 打到背面；-2 全反射。 */
static int refract_vec(V3 i, V3 nhat, double eta, V3* out) {
    double cosi = -vdot(i, nhat);
    if (cosi <= 0.0) return -1;
    double k = 1.0 - eta*eta*(1.0 - cosi*cosi);
    if (k < 0.0) return -2;
    *out = vadd(vscale(i, eta), vscale(nhat, eta*cosi - sqrt(k)));
    return 0;
}

/* 给定晶体轴 axis 与自转相位 phi（弧度），追迹一条 60 度楔角光路。
 * 成功时填偏角、方位偏角、出射仰角并返回 0；全反射等返回负值。 */
static int trace_wedge(double h_deg, V3 axis, double phi,
                       double* delta, double* d_az, double* elev_out) {
    double h = d2r(h_deg);
    V3 s = {-cos(h), -sin(h), 0.0};             /* 阳光传播方向 */
    /* 取一个垂直于晶体轴的基准向量，再绕轴转 phi 得到侧面法线 */
    V3 ref = fabs(axis.x) < 0.9 ? (V3){1,0,0} : (V3){0,0,1};
    V3 b = vnorm(vcross(axis, ref));
    V3 n0 = vrot(axis, phi, b);
    V3 n1 = vrot(axis, d2r(120.0), n0);          /* 相邻侧面法线 */

    V3 t1;
    int rc = refract_vec(s, n0, 1.0/N_ICE, &t1); /* 空气 -> 冰 */
    if (rc != 0) return rc;
    V3 t2;
    rc = refract_vec(t1, vscale(n1, -1.0), N_ICE, &t2); /* 冰 -> 空气 */
    if (rc != 0) return rc;

    V3 view = vscale(t2, -1.0);                  /* 观察者望向的方向 */
    *delta = r2d(acos(fmax(-1.0, fmin(1.0, vdot(s, t2)))));
    *elev_out = r2d(asin(fmax(-1.0, fmin(1.0, view.y))));
    double az = r2d(atan2(view.z, view.x));
    *d_az = fabs(az);
    return 0;
}

/* 由倾斜轴倾角 theta 构造晶体轴：倾斜轴取水平 x 方向（垂直太阳所在的 xy 平面），
 * 六棱柱轴从竖直 y 方向绕 x 轴转 theta。固定此约定后 D(h,theta) 单调，便于反演。 */
static V3 tilt_axis(double theta_deg) {
    V3 xaxis = {1,0,0};
    return vrot(xaxis, d2r(theta_deg), (V3){0,1,0});
}

/* 偏角 D(h, theta)：固定倾斜约定下，对晶体自转 phi 取可透射的最小大圆偏角。
 * 全反射无透射时返回负值。这是把倾角映射到偏角的参数化主函数。 */
static double deviation(double h_deg, double theta_deg) {
    if (h_deg < 0.0 || h_deg >= 90.0 || theta_deg < 0.0 || theta_deg > 90.0)
        return -1.0;
    V3 axis = tilt_axis(theta_deg);
    double best = -1.0;
    for (int k = 0; k < PHI_STEPS; k++) {
        double delta, daz, elev;
        if (trace_wedge(h_deg, axis, 2.0*M_PI*k/PHI_STEPS, &delta, &daz, &elev) != 0)
            continue;
        if (best < 0.0 || delta < best) best = delta;
    }
    return best;
}

/* 水平片状晶体（theta=0）的闭式最小方位偏角。
 * 把竖直面内的折射投影到水平面，等效折射率
 *   n_eff = sqrt(n^2 - sin^2 h) / cos h，
 * 再代入 60 度棱镜最小偏角 D = 2 asin(n_eff sin30) - 60。
 * 太阳高于临界角 arcsin(1/n) 时最小偏角光路全反射，返回负值。 */
static double min_azimuth_closed(double h_deg, double n) {
    if (h_deg < 0.0 || h_deg >= 90.0) return -1.0;
    double h = d2r(h_deg);
    if (sin(h) >= 1.0/n) return -1.0;
    double n_eff = sqrt(n*n - sin(h)*sin(h)) / cos(h);
    return r2d(2.0*asin(n_eff*sin(d2r(WEDGE_DEG/2.0))) - d2r(WEDGE_DEG));
}

/* 同高度角下，方位偏角 d_az 与大圆偏角 delta 的精确互换：
 * delta = 2 asin(cos h sin(d_az/2))。 */
static double az_to_greatcircle(double h_deg, double d_az_deg) {
    return r2d(2.0*asin(cos(d2r(h_deg)) * sin(d2r(d_az_deg)/2.0)));
}

/* 反演：给定太阳高度 h 与目标大圆偏角 target，求所需晶体倾角 theta。
 * D(h,theta) 随 theta 单调减小：theta=0 给出最大偏角（亮斑内缘），
 * theta 增大偏角减小。二分 50 次，残差远小于 1 度要求。
 * target 超出可达范围返回 -1。 */
static double tilt_for_deviation(double h_deg, double target_deg) {
    double d_max = deviation(h_deg, 0.0);     /* 内缘：水平晶体 */
    double d_min = deviation(h_deg, 90.0);    /* 倾角极限 */
    if (d_max < 0.0 || d_min < 0.0) return -1.0;
    if (target_deg > d_max + 1e-9 || target_deg < d_min - 1e-9) return -1.0;
    double lo = 0.0, hi = 90.0;
    for (int it = 0; it < 50; it++) {
        double mid = (lo + hi) / 2.0;
        if (deviation(h_deg, mid) > target_deg) lo = mid;
        else hi = mid;
    }
    return (lo + hi) / 2.0;
}

/* 逆标准正态分布的有理近似（Acklam），把均匀分位点 u 换成 z 分数 */
static double inv_normal(double u) {
    double t = sqrt(-2.0*log(fmin(u, 1.0-u)));
    double z = (t - (2.515517 + 0.802853*t + 0.010328*t*t) /
                     (1.0 + 1.432788*t + 0.189269*t*t + 0.001308*t*t*t));
    return u < 0.5 ? -z : z;
}

/* 倾角分布 -> 偏角分布宽度（用于参数化绘制）。
 * 高斯倾角分布（标准差 sigma_deg），取 samples 个等权分位样本，
 * 每个倾角经 D(h,theta) 映射为相对内缘的展开量，返回其标准差（度）。
 * sigma 越小宽度越接近 0，亮斑越像点。 */
static double deviation_spread(double h_deg, double sigma_deg, int samples) {
    double edge = deviation(h_deg, 0.0);
    double sum = 0.0, sum2 = 0.0;
    int n = 0;
    for (int i = 0; i < samples; i++) {
        double theta = fabs(inv_normal((i + 0.5) / samples) * sigma_deg);
        if (theta > 90.0) theta = 90.0;
        double d = deviation(h_deg, theta);
        if (d < 0.0) continue;
        double off = edge - d;                /* 倾角使偏角向内收，取正的展开量 */
        sum += off; sum2 += off*off; n++;
    }
    if (n == 0) return -1.0;
    double mean = sum / n;
    return sqrt(fmax(sum2/n - mean*mean, 0.0));
}

/* 偏角分布直方图：同样的高斯倾角采样，把展开量按 bin 宽（度）装箱，
 * bins 长度 nbins，归一化为相对权重；返回内缘偏角 edge。供渲染查表。 */
static double deviation_profile(double h_deg, double sigma_deg,
                                int samples, double bin_width, int nbins,
                                double* bins) {
    double edge = deviation(h_deg, 0.0);
    for (int b = 0; b < nbins; b++) bins[b] = 0.0;
    for (int i = 0; i < samples; i++) {
        double theta = fabs(inv_normal((i + 0.5) / samples) * sigma_deg);
        if (theta > 90.0) theta = 90.0;
        double d = deviation(h_deg, theta);
        if (d < 0.0) continue;
        int b = (int)((edge - d) / bin_width + 0.5);
        if (b >= 0 && b < nbins) bins[b] += 1.0;
    }
    double tot = 0.0;
    for (int b = 0; b < nbins; b++) tot += bins[b];
    if (tot > 0.0) for (int b = 0; b < nbins; b++) bins[b] /= tot;
    return edge;
}

static int failures = 0;
static void check(const char* name, int ok) {
    printf("%s=%d\n", name, ok ? 1 : 0);
    if (!ok) failures++;
}

int main(void) {
    /* 1. 闭式公式：太阳在地平线给出经典 22 度幻日（n=1.31 -> 21.84 度） */
    double d0 = min_azimuth_closed(0.0, N_ICE);
    check("horizon_about_22", fabs(d0 - 21.84) < 0.05);

    /* 2. 闭式与 3D 光线追迹在 theta=0 时方位偏角一致 */
    int az_match = 1, gc_match = 1, elev_match = 1;
    for (int h = 0; h <= 45; h += 5) {
        double cf = min_azimuth_closed((double)h, N_ICE);
        V3 axis = tilt_axis(0.0);
        double best_az = 1e9, best_delta = 1e9, best_elev = 0;
        for (int k = 0; k < PHI_STEPS; k++) {
            double delta, daz, elev;
            if (trace_wedge((double)h, axis, 2*M_PI*k/PHI_STEPS,
                            &delta, &daz, &elev) != 0) continue;
            if (delta < best_delta) {
                best_delta = delta; best_az = daz; best_elev = elev;
            }
        }
        if (fabs(cf - best_az) > 0.05) az_match = 0;
        if (fabs(az_to_greatcircle((double)h, cf) - best_delta) > 0.05) gc_match = 0;
        if (fabs(best_elev - h) > 0.1) elev_match = 0;
    }
    check("closed_matches_trace_az", az_match);
    check("gc_conversion_matches", gc_match);
    check("spot_at_sun_elevation", elev_match);

    /* 3. 临界高度 arcsin(1/n)：其上水平晶体最小偏角光路消失 */
    double hc = r2d(asin(1.0/N_ICE));
    check("critical_alt_about_50", fabs(hc - 49.76) < 0.05);
    check("closed_valid_below", min_azimuth_closed(hc-1.0, N_ICE) > 0.0);
    check("closed_none_above", min_azimuth_closed(hc+1.0, N_ICE) < 0.0);

    /* 4. D(h,theta) 随倾角单调减小（小倾角处允许数值噪声，取整体趋势） */
    int mono = 1;
    for (int h = 10; h <= 40; h += 15) {
        double prev = deviation((double)h, 0.0);
        for (int th = 5; th <= 80; th += 5) {
            double cur = deviation((double)h, (double)th);
            if (cur > prev + 0.02) mono = 0;
            prev = cur;
        }
    }
    check("D_decreases_with_tilt", mono);

    /* 5. 反演：给偏角求倾角，回代误差必须小于 1 度（实际远小于） */
    int inv_ok = 1;
    double worst = 0.0;
    for (int h = 10; h <= 40; h += 15) {
        double dmax = deviation((double)h, 0.0);
        double dmin = deviation((double)h, 90.0);
        for (int g = 1; g <= 8; g++) {
            double target = dmax + (dmin - dmax) * g / 9.0;
            double th = tilt_for_deviation((double)h, target);
            double back = deviation((double)h, th);
            double err = fabs(back - target);
            if (err > worst) worst = err;
            if (err > 1.0) inv_ok = 0;
        }
    }
    check("inverse_under_1deg", inv_ok);
    printf("inverse_worst_err=%.5f\n", worst);

    /* 6. 超出可达偏角范围必须报错 */
    double dmax25 = deviation(25.0, 0.0);
    check("inverse_out_of_range", tilt_for_deviation(25.0, dmax25 + 5.0) < 0.0);
    check("bad_inputs", deviation(-5.0, 10.0) < 0.0 &&
                        deviation(25.0, 100.0) < 0.0);

    /* 7. 色散：红光偏角小（内缘偏红）、蓝光偏角大（外缘偏蓝） */
    double red = min_azimuth_closed(0.0, 1.307);
    double blue = min_azimuth_closed(0.0, 1.317);
    check("red_inner_blue_outer", red < d0 && blue > d0);

    /* 8. 倾角越集中，亮斑越像点：偏角展开宽度随 sigma 单调增长。
     *    在 h=40 测量，那里最小偏角对倾角更敏感，量级仍远小于 1 度。 */
    double w1 = deviation_spread(40.0, 0.5, 300);
    double w2 = deviation_spread(40.0, 2.0, 300);
    double w3 = deviation_spread(40.0, 6.0, 300);
    check("concentrated_is_pointlike", w1 > 0.0 && w1 < w2 && w2 < w3);
    check("pointlike_sub_degree", w1 < 0.01);
    printf("spread_widths_deg=%.5f %.5f %.5f\n", w1, w2, w3);

    /* 8b. 渲染用直方图：归一化、小 sigma 质量集中在 0 号箱、大 sigma 向外摊开 */
    double bins[40];
    double edge = deviation_profile(40.0, 0.5, 400, 0.02, 40, bins);
    double tot = 0.0;
    for (int b = 0; b < 40; b++) tot += bins[b];
    check("profile_normalized", fabs(tot - 1.0) < 1e-9);
    check("profile_edge_matches", fabs(edge - deviation(40.0, 0.0)) < 1e-12);
    double bins_wide[40];
    deviation_profile(40.0, 6.0, 400, 0.02, 40, bins_wide);
    double mass0_narrow = bins[0], mass0_wide = bins_wide[0];
    check("narrow_concentrates_in_bin0", mass0_narrow > mass0_wide);

    /* 9. 高太阳高度：水平晶体内缘消失后，倾斜晶体仍有透射，但偏角被推远 */
    double d50 = deviation(55.0, 0.0);
    double d50t = deviation(55.0, 45.0);
    check("high_sun_tilt_still_transmits", d50 > 0.0 && d50t > 0.0);
    check("high_sun_spot_pushed_out", d50 > deviation(25.0, 0.0));

    /* 演示：典型太阳高度下的幻日内缘位置与可达偏角范围 */
    printf("\n-- demo: inner-edge deviation vs sun altitude --\n");
    for (int h = 0; h <= 60; h += 10) {
        double edge = deviation((double)h, 0.0);
        double far = deviation((double)h, 90.0);
        if (edge > 0.0)
            printf("h=%2d  inner=%.2f deg  tilted-limit=%.2f deg\n", h, edge, far);
        else
            printf("h=%2d  level crystals fully TIR; tilted only\n", h);
    }

    printf("\nall_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
