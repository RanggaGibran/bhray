#include "metric.h"
#include <math.h>

static double geodesic_rhs(double u) {
    return 1.5 * BH_RS * u * u - u;
}

static void rk4_step(double u, double du, double h, double *u_out, double *du_out) {
    double k1_u = du;
    double k1_du = geodesic_rhs(u);

    double k2_u = du + 0.5 * h * k1_du;
    double k2_du = geodesic_rhs(u + 0.5 * h * k1_u);

    double k3_u = du + 0.5 * h * k2_du;
    double k3_du = geodesic_rhs(u + 0.5 * h * k2_u);

    double k4_u = du + h * k3_du;
    double k4_du = geodesic_rhs(u + h * k3_u);

    *u_out = u + (h / 6.0) * (k1_u + 2.0 * k2_u + 2.0 * k3_u + k4_u);
    *du_out = du + (h / 6.0) * (k1_du + 2.0 * k2_du + 2.0 * k3_du + k4_du);
}

static double adaptive_step_size(double u, double du) {
    double h = 0.02;
    if (u > 0.2) {
        h = 0.005;
    }
    if (fabs(u - 1.0 / BH_RPH) < 0.04) {
        h = 0.0025;
    }
    double ad = fabs(du);
    if (ad * h > 0.02) {
        h = 0.02 / ad;
        if (h < 1e-6) {
            h = 1e-6;
        }
    }
    return h;
}

static double plane_y(Vec3 e1, Vec3 e2, double phi) {
    return cos(phi) * e1.y + sin(phi) * e2.y;
}

/* Strict-from-nonstrict sign check prevents double-counting when a root lands on y == 0. */
static int crossed_equator(double y_a, double y_b) {
    return (y_a > 0.0 && y_b <= 0.0) || (y_a < 0.0 && y_b >= 0.0);
}

static double bisect_crossing(Vec3 e1, Vec3 e2, double phi_lo, double phi_hi, double y_lo) {
    for (int i = 0; i < 8; i++) {
        double mid = 0.5 * (phi_lo + phi_hi);
        double y_mid = plane_y(e1, e2, mid);
        if (crossed_equator(y_lo, y_mid)) {
            phi_hi = mid;
        } else {
            phi_lo = mid;
            y_lo = y_mid;
        }
    }
    return 0.5 * (phi_lo + phi_hi);
}

static void record_disk_hit(TraceResult *res, Vec3 e1, Vec3 e2, double phi,
                            double u, double du, double phi_star, double b,
                            double r_disk_in, double r_disk_out) {
    if (res->hit_count >= BH_MAX_HITS || phi_star <= 1e-6) {
        return;
    }
    double u_star = u;
    double du_star = du;
    rk4_step(u, du, phi_star - phi, &u_star, &du_star);
    if (!(u_star > 0.0 && u_star < 1.0 / BH_RS)) {
        return;
    }

    double r_hit = 1.0 / u_star;
    if (!(r_hit >= r_disk_in && r_hit <= r_disk_out)) {
        return;
    }

    double c = cos(phi_star);
    double s = sin(phi_star);
    Vec3 p_hat = v3_add(v3_scale(e1, c), v3_scale(e2, s));
    Vec3 p_perp = v3_add(v3_scale(e1, -s), v3_scale(e2, c));
    double lapse = sqrt(fmax(1e-12, 1.0 - BH_RS * u_star));
    /* k_obs reverses the backward ray direction in the local static orthonormal frame. */
    Vec3 d_ray = v3_norm(v3_add(v3_scale(p_hat, -du_star / lapse),
                                v3_scale(p_perp, u_star)));

    DiskHit hit;
    hit.r = r_hit;
    hit.phi = phi_star;
    hit.pos = v3_scale(p_hat, r_hit);
    hit.k_obs = v3_scale(d_ray, -1.0);
    hit.b = b;
    res->hits[res->hit_count++] = hit;
}

double metric_hamiltonian(double u, double du) {
    return du * du + u * u * (1.0 - BH_RS * u);
}

TraceResult metric_trace_ray(Vec3 r0, Vec3 d0, double r_disk_in, double r_disk_out) {
    TraceResult res = {0};
    double r_len = v3_len(r0);
    double d0_len2 = v3_len2(d0);
    if (!isfinite(r_len) || !(r_len > BH_RS * 1.0001) ||
        !isfinite(d0_len2) || d0_len2 <= 0.0) {
        res.captured = 1;
        return res;
    }
    Vec3 dir = v3_norm(d0);
    if (v3_len2(dir) <= 1e-30) {
        res.captured = 1;
        return res;
    }

    Vec3 e1 = v3_scale(r0, 1.0 / r_len);
    double d_r = v3_dot(dir, e1);
    Vec3 d_perp = v3_sub(dir, v3_scale(e1, d_r));
    double d_phi = v3_len(d_perp);

    if (d_phi < 1e-7) {
        if (d_r < 0.0) {
            res.captured = 1;
        } else {
            res.captured = 0;
            res.escape_dir = dir;
        }
        return res;
    }

    Vec3 e2 = v3_scale(d_perp, 1.0 / d_phi);
    double u = 1.0 / r_len;
    double lapse0 = sqrt(1.0 - BH_RS * u);
    double du = -u * lapse0 * (d_r / d_phi);
    double b = d_phi / (u * lapse0);
    double h0 = metric_hamiltonian(u, du);

    const double u_cap = 1.0 / (BH_RS * 1.0001);
    const double max_phi = 10.0 * 3.14159265358979323846;
    const int max_steps = 8000;

    double phi = 0.0;
    double y_prev = e1.y;
    res.captured = 1;

    for (int step = 0; step < max_steps && phi < max_phi; step++) {
        double h = adaptive_step_size(u, du);
        double u_next = u;
        double du_next = du;
        rk4_step(u, du, h, &u_next, &du_next);
        double phi_next = phi + h;
        double y_next = plane_y(e1, e2, phi_next);

        /* Skip step-0 crossings when the camera starts in y == 0 (within FP rounding). */
        if (!(phi == 0.0 && fabs(y_prev) <= 1e-12) && crossed_equator(y_prev, y_next)) {
            double phi_star = bisect_crossing(e1, e2, phi, phi_next, y_prev);
            record_disk_hit(&res, e1, e2, phi, u, du, phi_star, b, r_disk_in, r_disk_out);
        }

        if (u_next < u_cap) {
            double h_cur = metric_hamiltonian(u_next, du_next);
            double err = (h0 > 1e-18) ? fabs(h_cur - h0) / h0 : fabs(h_cur - h0);
            if (err > res.max_hamiltonian_err) {
                res.max_hamiltonian_err = err;
            }
        }

        if (u_next <= 0.0) {
            double denom = u - u_next;
            double t = (denom > 1e-30) ? (u / denom) : 0.0;
            double phi_inf = phi + t * h;
            res.captured = 0;
            res.escape_dir = v3_norm(v3_add(v3_scale(e1, cos(phi_inf)),
                                            v3_scale(e2, sin(phi_inf))));
            break;
        }
        if (!isfinite(u_next) || !isfinite(du_next) || u_next >= u_cap) {
            res.captured = 1;
            break;
        }

        u = u_next;
        du = du_next;
        phi = phi_next;
        y_prev = y_next;
    }

    return res;
}
