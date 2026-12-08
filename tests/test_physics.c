#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../src/vec.h"
#include "../src/metric.h"
#include "../src/disk.h"
#include "../src/ppm.h"
#include "../src/render.h"

static void test_vec_algebra(void) {
    Vec3 a = v3(3.0, 4.0, 0.0);
    Vec3 b = v3(0.0, 0.0, 2.0);
    Vec3 c = v3_cross(v3_norm(a), v3_norm(b));
    assert(fabs(v3_len(a) - 5.0) < 1e-12);
    assert(fabs(v3_dot(a, b)) < 1e-12);
    assert(fabs(v3_len(c) - 1.0) < 1e-12);
    Vec3 z = v3_norm(v3(0.0, 0.0, 0.0));
    assert(z.x == 0.0 && z.y == 0.0 && z.z == 0.0);

    Vec3 sum = v3_add(a, b);
    Vec3 diff = v3_sub(a, b);
    Vec3 scaled = v3_scale(a, 2.0);
    assert(fabs(sum.x - 3.0) < 1e-12 && fabs(sum.y - 4.0) < 1e-12 && fabs(sum.z - 2.0) < 1e-12);
    assert(fabs(diff.x - 3.0) < 1e-12 && fabs(diff.y - 4.0) < 1e-12 && fabs(diff.z + 2.0) < 1e-12);
    assert(fabs(scaled.x - 6.0) < 1e-12 && fabs(scaled.y - 8.0) < 1e-12 && fabs(scaled.z) < 1e-12);
    assert(fabs(v3_len2(a) - 25.0) < 1e-12);
}

static void test_metric_radial_rays(void) {
    Vec3 r0 = v3(0.0, 0.0, 26.0);
    Vec3 d_in = v3(0.0, 0.0, -1.0);
    TraceResult in_res = metric_trace_ray(r0, d_in, BH_ISCO, 18.0);
    assert(in_res.captured == 1);
    assert(in_res.hit_count == 0);
    assert(isfinite(in_res.max_hamiltonian_err));
    assert(isfinite(in_res.escape_dir.x) && isfinite(in_res.escape_dir.y) && isfinite(in_res.escape_dir.z));

    Vec3 r0_off = v3(3.0, 4.0, 12.0);
    Vec3 d_off_in = v3_norm(v3_scale(r0_off, -1.0));
    TraceResult off_res = metric_trace_ray(r0_off, d_off_in, BH_ISCO, 18.0);
    assert(off_res.captured == 1);
    assert(off_res.hit_count == 0);
    assert(isfinite(off_res.max_hamiltonian_err));

    Vec3 d_out = v3(0.0, 0.0, 1.0);
    TraceResult out_res = metric_trace_ray(r0, d_out, BH_ISCO, 18.0);
    assert(out_res.captured == 0);
    assert(out_res.hit_count == 0);
    assert(out_res.escape_dir.x == d_out.x &&
           out_res.escape_dir.y == d_out.y &&
           out_res.escape_dir.z == d_out.z);
    assert(isfinite(out_res.max_hamiltonian_err));
}

static void assert_valid_disk_hit(const DiskHit *hit, double r_in, double r_out, double expected_b) {
    assert(isfinite(hit->r) && hit->r >= r_in && hit->r <= r_out);
    assert(isfinite(hit->phi) && hit->phi > 1e-6);
    assert(fabs(v3_len(hit->pos) - hit->r) < 1e-9);
    assert(fabs(hit->pos.y) < 1e-2);
    assert(fabs(v3_len(hit->k_obs) - 1.0) < 1e-12);
    assert(fabs(hit->b - expected_b) < 1e-9);
}

static TraceResult trace_from_basis(Vec3 r0, Vec3 e2, double b) {
    double r_len = v3_len(r0);
    Vec3 e1 = v3_norm(r0);
    double d_phi = b * sqrt(1.0 - BH_RS / r_len) / r_len;
    double d_r = -sqrt(1.0 - d_phi * d_phi);
    Vec3 d0 = v3_add(v3_scale(e1, d_r), v3_scale(e2, d_phi));
    return metric_trace_ray(r0, d0, BH_ISCO, 18.0);
}

static void test_metric_hamiltonian_conservation(void) {
    Vec3 r0 = v3(0.0, 2.0, 26.0);
    double r_len = v3_len(r0);
    Vec3 e2 = v3(1.0, 0.0, 0.0);
    double b = 6.0;
    double d_phi = b * sqrt(1.0 - BH_RS / r_len) / r_len;
    double d_r = -sqrt(1.0 - d_phi * d_phi);

    double u0 = 1.0 / r_len;
    double du0 = -u0 * sqrt(1.0 - BH_RS * u0) * (d_r / d_phi);
    assert(fabs(metric_hamiltonian(u0, du0) - 1.0 / (b * b)) < 1e-12);

    TraceResult res = trace_from_basis(r0, e2, b);
    assert(res.captured == 0);
    assert(isfinite(res.max_hamiltonian_err) && res.max_hamiltonian_err < 1e-6);

    TraceResult res_hit = trace_from_basis(r0, e2, 8.0);
    assert(res_hit.captured == 0);
    assert(isfinite(res_hit.max_hamiltonian_err) && res_hit.max_hamiltonian_err < 1e-6);
    assert(res_hit.hit_count >= 1);
    for (int i = 0; i < res_hit.hit_count; i++) {
        assert_valid_disk_hit(&res_hit.hits[i], BH_ISCO, 18.0, 8.0);
    }
}

static void test_metric_critical_impact(void) {
    Vec3 r0 = v3(0.0, 0.0, 100.0);
    Vec3 e2 = v3(1.0, 0.0, 0.0);
    double b_c = 3.0 * sqrt(3.0);

    TraceResult res_in = trace_from_basis(r0, e2, b_c - 1e-3);
    assert(res_in.captured == 1);
    assert(isfinite(res_in.max_hamiltonian_err));

    TraceResult res_out = trace_from_basis(r0, e2, b_c + 1e-3);
    assert(res_out.captured == 0);
    assert(res_out.max_hamiltonian_err < 1e-6);
    assert(fabs(v3_len(res_out.escape_dir) - 1.0) < 1e-12);
}

static void test_metric_einstein_deflection(void) {
    Vec3 r0 = v3(60.0, 0.0, 1000.0);
    Vec3 d0 = v3(0.0, 0.0, -1.0);
    TraceResult res = metric_trace_ray(r0, d0, BH_ISCO, 18.0);
    assert(res.captured == 0);
    double dot = fmax(-1.0, fmin(1.0, v3_dot(d0, res.escape_dir)));
    double angle = acos(dot);
    double b = 60.0 / sqrt(1.0 - BH_RS / v3_len(r0));
    double pi = acos(-1.0);
    double expected_2pn = 2.0 * BH_RS / b + 15.0 * pi * 1.0 / (4.0 * b * b);
    double expected_1pn = 2.0 * BH_RS / 60.0;
    assert(fabs(angle - expected_2pn) / expected_2pn < 0.005);
    assert(fabs(angle - expected_1pn) / expected_1pn < 0.06);

    Vec3 r0_far = v3(200.0, 0.0, 4000.0);
    TraceResult far = metric_trace_ray(r0_far, d0, BH_ISCO, 18.0);
    assert(far.captured == 0);
    double ang_far = acos(fmax(-1.0, fmin(1.0, v3_dot(d0, far.escape_dir))));
    double exp_far = 2.0 * BH_RS / 200.0;
    assert(fabs(ang_far - exp_far) / exp_far < 0.02);
}

static void test_metric_equatorial_camera(void) {
    Vec3 r0 = v3(0.0, 0.0, 26.0);
    TraceResult res1 = metric_trace_ray(r0, v3_norm(v3(0.0, 0.05, -1.0)), BH_ISCO, 18.0);
    assert(res1.captured == 1);
    assert(res1.hit_count == 0);

    Vec3 d2 = v3_norm(v3(0.25, 0.05, -1.0));
    double r_len = v3_len(r0);
    double d2_phi = hypot(d2.x, d2.y);
    double expected_b2 = d2_phi * r_len / sqrt(1.0 - BH_RS / r_len);
    TraceResult res2 = metric_trace_ray(r0, d2, BH_ISCO, 18.0);
    assert(res2.captured == 0);
    assert(res2.hit_count == 1);
    assert_valid_disk_hit(&res2.hits[0], BH_ISCO, 18.0, expected_b2);
    assert(res2.hits[0].phi > 1.0);
    assert(res2.hits[0].k_obs.y > 0.0 && res2.hits[0].k_obs.z > 0.0);

    Vec3 r0_eps = v3(0.0, -1e-15, 26.0);
    TraceResult res3 = metric_trace_ray(r0_eps, v3_norm(v3(0.0, 0.05, -1.0)), BH_ISCO, 18.0);
    assert(res3.hit_count == 0);
}

static TraceResult trace_from_basis_bounds(Vec3 r0, Vec3 e2, double b, double r_in, double r_out) {
    double r_len = v3_len(r0);
    Vec3 e1 = v3_norm(r0);
    double d_phi = b * sqrt(1.0 - BH_RS / r_len) / r_len;
    double d_r = -sqrt(1.0 - d_phi * d_phi);
    Vec3 d0 = v3_add(v3_scale(e1, d_r), v3_scale(e2, d_phi));
    return metric_trace_ray(r0, d0, r_in, r_out);
}

static void test_metric_multi_crossing_and_cap(void) {
    Vec3 r0 = v3(0.0, 4.0, 26.0);
    Vec3 e2 = v3_norm(v3(0.0, -26.0, 4.0));
    double b_c = 3.0 * sqrt(3.0);

    /* (a) Off-equator lensed ray crossing [BH_ISCO, 18] on both inbound and outbound legs. */
    double b_lensed = b_c + 0.05;
    TraceResult res = trace_from_basis_bounds(r0, e2, b_lensed, BH_ISCO, 18.0);
    assert(res.captured == 0);
    assert(res.hit_count >= 2);
    assert(isfinite(res.max_hamiltonian_err) && res.max_hamiltonian_err < 1e-6);
    assert(isfinite(res.escape_dir.x) && isfinite(res.escape_dir.y) && isfinite(res.escape_dir.z));
    assert(fabs(v3_len(res.escape_dir) - 1.0) < 1e-12);
    for (int i = 0; i < res.hit_count; i++) {
        assert_valid_disk_hit(&res.hits[i], BH_ISCO, 18.0, b_lensed);
        if (i > 0) {
            assert(res.hits[i].phi > res.hits[i - 1].phi);
        }
    }

    /* (b) Grazing multi-orbit ray near b_c crossing > BH_MAX_HITS times without overflowing hits[]. */
    double b_grazing = b_c + 1e-6;
    TraceResult cap_res = trace_from_basis_bounds(r0, e2, b_grazing, BH_RPH, 18.0);
    assert(cap_res.captured == 0);
    assert(cap_res.hit_count == BH_MAX_HITS);
    assert(isfinite(cap_res.max_hamiltonian_err) && cap_res.max_hamiltonian_err < 1e-6);
    assert(isfinite(cap_res.escape_dir.x) && isfinite(cap_res.escape_dir.y) && isfinite(cap_res.escape_dir.z));
    assert(fabs(v3_len(cap_res.escape_dir) - 1.0) < 1e-12);
    for (int i = 0; i < cap_res.hit_count; i++) {
        assert_valid_disk_hit(&cap_res.hits[i], BH_RPH, 18.0, b_grazing);
        if (i > 0) {
            assert(cap_res.hits[i].phi > cap_res.hits[i - 1].phi);
        }
    }
}

static void test_nan_input_guards(void) {
    TraceResult nan_pos = metric_trace_ray(v3(NAN, 0.0, 26.0), v3(0.0, 0.0, -1.0), BH_ISCO, 18.0);
    assert(nan_pos.captured == 1 && nan_pos.hit_count == 0);

    TraceResult nan_dir = metric_trace_ray(v3(0.0, 0.0, 26.0), v3(0.0, NAN, -1.0), BH_ISCO, 18.0);
    assert(nan_dir.captured == 1 && nan_dir.hit_count == 0);

    TraceResult zero_dir = metric_trace_ray(v3(0.0, 0.0, 26.0), v3(0.0, 0.0, 0.0), BH_ISCO, 18.0);
    assert(zero_dir.captured == 1 && zero_dir.hit_count == 0);

    TraceResult inf_pos = metric_trace_ray(v3(INFINITY, 0.0, 0.0), v3(0.0, 0.0, -1.0), BH_ISCO, 18.0);
    assert(inf_pos.captured == 1 && inf_pos.hit_count == 0);

    double beta_nan = disk_orbital_beta(NAN);
    assert(isfinite(beta_nan) && beta_nan > 0.0 && beta_nan < 1.0);

    double g_nan = disk_doppler_g(v3(NAN, 0.0, 0.0), v3(0.0, 0.0, 1.0));
    assert(isfinite(g_nan) && g_nan > 0.0);

    DiskHit nan_hit = {
        .r = NAN,
        .phi = 1.0,
        .pos = v3(10.0, 0.0, 0.0),
        .k_obs = v3(0.0, 0.0, 1.0),
        .b = 10.0
    };
    Vec3 rgb = v3(-1.0, -1.0, -1.0);
    double alpha = -1.0;
    disk_sample(nan_hit, BH_ISCO, 18.0, &rgb, &alpha);
    assert(alpha == 0.0 && rgb.x == 0.0 && rgb.y == 0.0 && rgb.z == 0.0);

    DiskHit valid_hit = {
        .r = 10.0,
        .phi = 1.0,
        .pos = v3(10.0, 0.0, 0.0),
        .k_obs = v3(0.0, 0.0, 1.0),
        .b = 10.0
    };
    rgb = v3(-1.0, -1.0, -1.0);
    alpha = -1.0;
    disk_sample(valid_hit, NAN, 18.0, &rgb, &alpha);
    assert(alpha == 0.0 && rgb.x == 0.0 && rgb.y == 0.0 && rgb.z == 0.0);

    rgb = v3(-1.0, -1.0, -1.0);
    alpha = -1.0;
    disk_sample(valid_hit, BH_ISCO, NAN, &rgb, &alpha);
    assert(alpha == 0.0 && rgb.x == 0.0 && rgb.y == 0.0 && rgb.z == 0.0);

    Vec3 sky_nan = sky_sample(v3(NAN, 0.0, 0.0));
    assert(sky_nan.x == 0.0 && sky_nan.y == 0.0 && sky_nan.z == 0.0);
    Vec3 sky_inf = sky_sample(v3(INFINITY, 0.0, 0.0));
    assert(sky_inf.x == 0.0 && sky_inf.y == 0.0 && sky_inf.z == 0.0);
}

static void test_disk_isco_velocity(void) {
    assert(fabs(disk_orbital_beta(BH_ISCO) - 0.5) < 1e-12);
    double beta_ph = disk_orbital_beta(BH_RPH);
    double beta_in = disk_orbital_beta(BH_RS);
    assert(isfinite(beta_ph) && beta_ph > 0.0 && beta_ph < 1.0);
    assert(isfinite(beta_in) && beta_in > 0.0 && beta_in < 1.0);
}

static void test_disk_doppler_asymmetry(void) {
    Vec3 k_obs = v3(0.0, 0.0, 1.0);
    double g_left = disk_doppler_g(v3(-10.0, 0.0, 0.0), k_obs);
    double g_right = disk_doppler_g(v3(10.0, 0.0, 0.0), k_obs);
    assert(isfinite(g_left) && isfinite(g_right));
    assert(g_left > 1.0);
    assert(g_left > g_right);
    assert(g_right > 0.0 && g_right < 1.0);

    double g_guard = disk_doppler_g(v3(BH_RPH, 0.0, 0.0), k_obs);
    assert(isfinite(g_guard) && g_guard > 0.0);
}

static void assert_vec3_finite_nonneg(Vec3 c) {
    assert(isfinite(c.x) && isfinite(c.y) && isfinite(c.z));
    assert(c.x >= 0.0 && c.y >= 0.0 && c.z >= 0.0);
}

static void test_disk_and_sky_finite(void) {
    for (int i = 0; i <= 12; i++) {
        double r = BH_ISCO + (double)i;
        double phi = 0.35 * (double)i;
        DiskHit hit = {
            .r = r,
            .phi = phi,
            .pos = v3(r * cos(phi), 0.0, r * sin(phi)),
            .k_obs = v3_norm(v3(0.2, 0.3, 1.0)),
            .b = r
        };
        Vec3 rgb = v3(-1.0, -1.0, -1.0);
        double alpha = -1.0;
        disk_sample(hit, BH_ISCO, 18.0, &rgb, &alpha);
        assert_vec3_finite_nonneg(rgb);
        assert(isfinite(alpha) && alpha >= 0.0 && alpha <= 1.0);
        if (i == 0 || i == 12) {
            assert(alpha == 0.0 && rgb.x == 0.0 && rgb.y == 0.0 && rgb.z == 0.0);
        } else {
            assert(alpha > 0.0);
        }
    }

    DiskHit out_of_range = {
        .r = 25.0,
        .phi = 1.0,
        .pos = v3(25.0, 0.0, 0.0),
        .k_obs = v3(0.0, 0.0, 1.0),
        .b = 25.0
    };
    Vec3 rgb_oo = v3(-1.0, -1.0, -1.0);
    double alpha_oo = -1.0;
    disk_sample(out_of_range, BH_ISCO, 18.0, &rgb_oo, &alpha_oo);
    assert(alpha_oo == 0.0 && rgb_oo.x == 0.0 && rgb_oo.y == 0.0 && rgb_oo.z == 0.0);

    Vec3 c_cool = disk_blackbody_rgb(1500.0);
    Vec3 c_hot = disk_blackbody_rgb(6500.0);
    assert_vec3_finite_nonneg(c_cool);
    assert_vec3_finite_nonneg(c_hot);
    double lum_cool = 0.2126 * c_cool.x + 0.7152 * c_cool.y + 0.0722 * c_cool.z;
    double lum_hot = 0.2126 * c_hot.x + 0.7152 * c_hot.y + 0.0722 * c_hot.z;
    assert(lum_hot > lum_cool);
    assert(c_hot.z > c_cool.z);

    Vec3 dirs[6] = {
        v3(1.0, 0.0, 0.0),
        v3(0.0, 1.0, 0.0),
        v3(0.0, 0.0, 1.0),
        v3_norm(v3(1.0, 1.0, 1.0)),
        v3_norm(v3(-1.0, 0.1, -0.7)),
        v3_norm(v3(0.3, -0.9, 0.4))
    };
    for (int i = 0; i < 6; i++) {
        Vec3 sky = sky_sample(dirs[i]);
        assert_vec3_finite_nonneg(sky);
    }
}

static void test_tonemap_bounds(void) {
    Vec3 z = tone_aces_srgb(v3(0.0, 0.0, 0.0), 1.0);
    assert(z.x == 0.0 && z.y == 0.0 && z.z == 0.0);

    Vec3 bright = tone_aces_srgb(v3(1e4, 1e4, 1e4), 1.0);
    assert(isfinite(bright.x) && isfinite(bright.y) && isfinite(bright.z));
    assert(bright.x >= 0.95 && bright.x <= 1.0);
    assert(bright.y >= 0.95 && bright.y <= 1.0);
    assert(bright.z >= 0.95 && bright.z <= 1.0);

    Vec3 mid = tone_aces_srgb(v3(0.5, 1.0, 2.0), 1.0);
    assert(isfinite(mid.x) && isfinite(mid.y) && isfinite(mid.z));
    assert(mid.x >= 0.0 && mid.x <= mid.y && mid.y <= mid.z && mid.z <= 1.0);
    Vec3 scaled = tone_aces_srgb(v3(0.25, 0.5, 1.0), 2.0);
    assert(fabs(scaled.x - mid.x) < 1e-12 &&
           fabs(scaled.y - mid.y) < 1e-12 &&
           fabs(scaled.z - mid.z) < 1e-12);

    Vec3 bad = tone_aces_srgb(v3(-5.0, NAN, INFINITY), 1.0);
    assert(bad.x == 0.0);
    assert(bad.y == 0.0);
    assert(isfinite(bad.z) && bad.z >= 0.0 && bad.z <= 1.0);

    Vec3 bad_exp = tone_aces_srgb(v3(1.0, 1.0, 1.0), -1.0);
    assert(bad_exp.x == 0.0 && bad_exp.y == 0.0 && bad_exp.z == 0.0);
    Vec3 nan_exp = tone_aces_srgb(v3(1.0, 1.0, 1.0), NAN);
    assert(nan_exp.x == 0.0 && nan_exp.y == 0.0 && nan_exp.z == 0.0);
}

static void test_ppm_write_and_errors(void) {
    const char *tmp_path = "/tmp/bhray_test.ppm";
    Vec3 buf[6] = {
        v3(0.0, 0.0, 0.0),
        v3(1.0, 0.0, 0.0),
        v3(0.0, 1.0, 0.0),
        v3(0.0, 0.0, 1.0),
        v3(1e4, 1e4, 1e4),
        v3(-1.0, NAN, INFINITY)
    };

    assert(ppm_write_rgb(tmp_path, 3, 2, buf, 1.0) == 0);

    FILE *fp = fopen(tmp_path, "rb");
    assert(fp != NULL);
    unsigned char raw[64];
    size_t nread = fread(raw, 1, sizeof(raw), fp);
    fclose(fp);
    remove(tmp_path);

    const char *expected_hdr = "P6\n3 2\n255\n";
    size_t hdr_len = strlen(expected_hdr);
    assert(nread == hdr_len + 3 * 2 * 3);
    assert(memcmp(raw, expected_hdr, hdr_len) == 0);
    /* First pixel (0,0,0) -> 0,0,0; fifth pixel (1e4,1e4,1e4) -> 255,255,255. */
    assert(raw[hdr_len + 0] == 0 && raw[hdr_len + 1] == 0 && raw[hdr_len + 2] == 0);
    assert(raw[hdr_len + 12] == 255 && raw[hdr_len + 13] == 255 && raw[hdr_len + 14] == 255);
    /* Sixth pixel (-1, NaN, Inf) -> sanitized 0, 0, 255. */
    assert(raw[hdr_len + 15] == 0 && raw[hdr_len + 16] == 0 && raw[hdr_len + 17] == 255);

    assert(ppm_write_rgb("/nonexistent_dir/out.ppm", 2, 2, buf, 1.0) == -1);
    assert(ppm_write_rgb(NULL, 2, 2, buf, 1.0) == -1);
    assert(ppm_write_rgb(tmp_path, 2, 2, NULL, 1.0) == -1);
    assert(ppm_write_rgb(tmp_path, 0, 2, buf, 1.0) == -1);
    assert(ppm_write_rgb(tmp_path, 2, 0, buf, 1.0) == -1);
    assert(ppm_write_rgb(tmp_path, -3, 2, buf, 1.0) == -1);

    ppm_print_ansi(0, 0, NULL, 1.0);
    ppm_print_ansi(2, 0, buf, 1.0);

    assert(ppm_fprint_ansi(NULL, 2, 3, buf, 1.0) == -1);
    FILE *ansi_tmp = tmpfile();
    assert(ansi_tmp != NULL);
    assert(ppm_fprint_ansi(ansi_tmp, 0, 0, NULL, 1.0) == -1);
    assert(ppm_fprint_ansi(ansi_tmp, 2, 0, buf, 1.0) == -1);
    assert(ppm_fprint_ansi(ansi_tmp, 2, 3, NULL, 1.0) == -1);
    assert(ppm_fprint_ansi(ansi_tmp, 2, 3, buf, 1.0) == 0);

    rewind(ansi_tmp);
    char ansi_out[512];
    size_t ansi_len = fread(ansi_out, 1, sizeof(ansi_out) - 1, ansi_tmp);
    fclose(ansi_tmp);
    assert(ansi_len > 0 && ansi_len < sizeof(ansi_out) - 1);
    ansi_out[ansi_len] = '\0';
    assert(strstr(ansi_out, "\x1b[38;2;") != NULL);
    assert(strstr(ansi_out, "▀") != NULL);
}

static void test_tonemap_and_ppm_roundtrip(void) {
    test_tonemap_bounds();
    test_ppm_write_and_errors();
}

static double rgb_luminance(Vec3 c) {
    return 0.2126 * c.x + 0.7152 * c.y + 0.0722 * c.z;
}

static void assert_invalid_config(const RenderConfig *bad) {
    char err[128];
    err[0] = '\0';
    assert(render_validate_config(bad, err, sizeof(err)) == -1);
    assert(err[0] != '\0');
}

static void test_render_config_validation(void) {
    RenderConfig def = render_default_config();
    char err[128];
    memset(err, 0, sizeof(err));
    assert(render_validate_config(&def, err, sizeof(err)) == 0);
    assert(fabs(def.dist - 26.0) < 1e-12);
    assert(fabs(def.fov_deg - 45.0) < 1e-12);
    assert(fabs(def.azim_deg - 0.0) < 1e-12);

    RenderConfig bad = def;
    bad.dist = 2.0;
    assert_invalid_config(&bad);

    bad = def;
    bad.dist = 2.1;
    assert_invalid_config(&bad);

    bad = def;
    bad.width = 0;
    assert_invalid_config(&bad);

    bad = def;
    bad.height = -1;
    assert_invalid_config(&bad);

    bad = def;
    bad.samples = 0;
    assert_invalid_config(&bad);

    bad = def;
    bad.threads = 0;
    assert_invalid_config(&bad);

    bad = def;
    bad.fov_deg = 180.0;
    assert_invalid_config(&bad);

    bad = def;
    bad.fov_deg = 0.0;
    assert_invalid_config(&bad);

    bad = def;
    bad.exposure = 0.0;
    assert_invalid_config(&bad);

    bad = def;
    bad.azim_deg = NAN;
    assert_invalid_config(&bad);

    bad = def;
    bad.azim_deg = INFINITY;
    assert_invalid_config(&bad);

    assert_invalid_config(NULL);
    assert(render_validate_config(&bad, NULL, 0) == -1);
}

static void test_render_thread_determinism(void) {
    RenderConfig cfg1 = render_default_config();
    cfg1.width = 49;
    cfg1.height = 37;
    cfg1.samples = 1;
    cfg1.threads = 1;

    RenderConfig cfg5 = cfg1;
    cfg5.threads = 5;

    size_t count = (size_t)cfg1.width * (size_t)cfg1.height;
    Vec3 *buf1 = calloc(count, sizeof(Vec3));
    Vec3 *buf5 = calloc(count, sizeof(Vec3));
    assert(buf1 != NULL && buf5 != NULL);

    assert(render_scene(&cfg1, buf1) == 0);
    assert(render_scene(&cfg5, buf5) == 0);
    assert(memcmp(buf1, buf5, count * sizeof(Vec3)) == 0);

    free(buf1);
    free(buf5);

    /* Verify edge case where thread count exceeds image row count. */
    RenderConfig tiny1 = cfg1;
    tiny1.width = 7;
    tiny1.height = 3;
    tiny1.threads = 1;
    RenderConfig tiny6 = tiny1;
    tiny6.threads = 6;

    size_t tiny_count = (size_t)tiny1.width * (size_t)tiny1.height;
    Vec3 *tbuf1 = calloc(tiny_count, sizeof(Vec3));
    Vec3 *tbuf6 = calloc(tiny_count, sizeof(Vec3));
    assert(tbuf1 != NULL && tbuf6 != NULL);

    assert(render_scene(&tiny1, tbuf1) == 0);
    assert(render_scene(&tiny6, tbuf6) == 0);
    assert(memcmp(tbuf1, tbuf6, tiny_count * sizeof(Vec3)) == 0);

    assert(render_scene(&tiny1, NULL) == -1);
    tiny1.width = 0;
    assert(render_scene(&tiny1, tbuf1) == -1);

    free(tbuf1);
    free(tbuf6);
}

static void assert_shadow_and_asymmetry(const Vec3 *buf, int width, int height) {
    double sum_left = 0.0;
    double sum_right = 0.0;
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            Vec3 c = buf[(size_t)y * (size_t)width + (size_t)x];
            assert_vec3_finite_nonneg(c);
            double lum = rgb_luminance(c);
            if (x < width / 2) {
                sum_left += lum;
            } else {
                sum_right += lum;
            }
        }
    }

    Vec3 center = buf[(size_t)(height / 2) * (size_t)width + (size_t)(width / 2)];
    assert(rgb_luminance(center) < 1e-4);
    assert(sum_left > 1.2 * sum_right);
}

static void test_render_shadow_and_asymmetry(void) {
    RenderConfig cfg = render_default_config();
    cfg.width = 64;
    cfg.height = 36;
    cfg.samples = 2;
    cfg.threads = 4;
    cfg.dist = 26.0;
    cfg.tilt_deg = 82.0;

    size_t count = (size_t)cfg.width * (size_t)cfg.height;
    Vec3 *buf = calloc(count, sizeof(Vec3));
    assert(buf != NULL);
    assert(render_scene(&cfg, buf) == 0);
    assert_shadow_and_asymmetry(buf, cfg.width, cfg.height);
    free(buf);
}

static void test_render_azim_orbit(void) {
    RenderConfig cfg0 = render_default_config();
    cfg0.width = 48;
    cfg0.height = 27;
    cfg0.samples = 1;
    cfg0.threads = 4;
    cfg0.dist = 36.0;
    cfg0.fov_deg = 46.0;
    cfg0.azim_deg = 0.0;

    RenderConfig cfg360 = cfg0;
    cfg360.azim_deg = 360.0;

    RenderConfig cfg90 = cfg0;
    cfg90.azim_deg = 90.0;

    size_t count = (size_t)cfg0.width * (size_t)cfg0.height;
    Vec3 *buf0 = calloc(count, sizeof(Vec3));
    Vec3 *buf360 = calloc(count, sizeof(Vec3));
    Vec3 *buf90 = calloc(count, sizeof(Vec3));
    assert(buf0 != NULL && buf360 != NULL && buf90 != NULL);

    assert(render_scene(&cfg0, buf0) == 0);
    assert(render_scene(&cfg360, buf360) == 0);
    assert(render_scene(&cfg90, buf90) == 0);

    double max_wrap_diff = 0.0;
    double max_rot_diff = 0.0;
    for (size_t i = 0; i < count; i++) {
        double dx = fabs(buf0[i].x - buf360[i].x);
        double dy = fabs(buf0[i].y - buf360[i].y);
        double dz = fabs(buf0[i].z - buf360[i].z);
        double dwrap = fmax(dx, fmax(dy, dz));
        if (dwrap > max_wrap_diff) max_wrap_diff = dwrap;

        double rx = fabs(buf0[i].x - buf90[i].x);
        double ry = fabs(buf0[i].y - buf90[i].y);
        double rz = fabs(buf0[i].z - buf90[i].z);
        double drot = fmax(rx, fmax(ry, rz));
        if (drot > max_rot_diff) max_rot_diff = drot;
    }

    assert(max_wrap_diff < 1e-12);
    assert(max_rot_diff > 1e-2);
    assert_shadow_and_asymmetry(buf90, cfg90.width, cfg90.height);

    /* Pole cameras (0 and 180 deg) with nonzero azimuth must produce valid, non-black images. */
    double pole_tilts[2] = {0.0, 180.0};
    for (int p = 0; p < 2; p++) {
        RenderConfig pole = cfg0;
        pole.tilt_deg = pole_tilts[p];
        pole.azim_deg = 45.0;
        assert(render_scene(&pole, buf0) == 0);
        double max_lum = 0.0;
        for (size_t i = 0; i < count; i++) {
            assert_vec3_finite_nonneg(buf0[i]);
            double lum = rgb_luminance(buf0[i]);
            if (lum > max_lum) max_lum = lum;
        }
        Vec3 center = buf0[(size_t)(pole.height / 2) * (size_t)pole.width + (size_t)(pole.width / 2)];
        assert(rgb_luminance(center) < 1e-4);
        assert(max_lum > 1e-2);
    }

    /* Confirm pole azimuth rotates the view rather than snapping to a fixed up vector. */
    RenderConfig pole0 = cfg0;
    pole0.tilt_deg = 0.0;
    pole0.azim_deg = 0.0;
    assert(render_scene(&pole0, buf360) == 0);
    RenderConfig pole45 = pole0;
    pole45.azim_deg = 45.0;
    assert(render_scene(&pole45, buf0) == 0);
    double max_pole_rot = 0.0;
    for (size_t i = 0; i < count; i++) {
        double d = fabs(buf360[i].x - buf0[i].x);
        if (d > max_pole_rot) max_pole_rot = d;
    }
    assert(max_pole_rot > 1e-2);

    free(buf0);
    free(buf360);
    free(buf90);
}

int main(void) {
    test_vec_algebra();
    test_metric_radial_rays();
    test_metric_hamiltonian_conservation();
    test_metric_critical_impact();
    test_metric_einstein_deflection();
    test_metric_equatorial_camera();
    test_metric_multi_crossing_and_cap();
    test_nan_input_guards();
    test_disk_isco_velocity();
    test_disk_doppler_asymmetry();
    test_disk_and_sky_finite();
    test_tonemap_and_ppm_roundtrip();
    test_render_config_validation();
    test_render_thread_determinism();
    test_render_shadow_and_asymmetry();
    test_render_azim_orbit();
    printf("All physics tests passed.\n");
    return 0;
}
