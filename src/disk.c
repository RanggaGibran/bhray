#include "disk.h"
#include <math.h>
#include <stdint.h>

static double clamp01(double x) {
    if (x < 0.0) {
        return 0.0;
    }
    if (x > 1.0) {
        return 1.0;
    }
    return x;
}

static double smoothstep(double edge0, double edge1, double x) {
    if (edge1 <= edge0) {
        return (x >= edge1) ? 1.0 : 0.0;
    }
    double t = clamp01((x - edge0) / (edge1 - edge0));
    return t * t * (3.0 - 2.0 * t);
}

static double lerp(double a, double b, double t) {
    return a + (b - a) * t;
}

/* SplitMix-style 32-bit hash for deterministic procedural noise and starfields. */
static uint32_t hash_u32(uint32_t x) {
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    return x;
}

static double hash3_to_unit(int x, int y, int z, uint32_t seed) {
    uint32_t h = seed;
    h = hash_u32(h ^ (uint32_t)x * 374761393u);
    h = hash_u32(h ^ (uint32_t)y * 668265263u);
    h = hash_u32(h ^ (uint32_t)z * 2147483647u);
    return (double)(h & 0x00ffffffu) / (double)0x01000000u;
}

static double value_noise_3d(Vec3 p, uint32_t seed) {
    double fx = floor(p.x);
    double fy = floor(p.y);
    double fz = floor(p.z);
    int ix = (int)fx;
    int iy = (int)fy;
    int iz = (int)fz;

    double tx = p.x - fx;
    double ty = p.y - fy;
    double tz = p.z - fz;
    double ux = tx * tx * (3.0 - 2.0 * tx);
    double uy = ty * ty * (3.0 - 2.0 * ty);
    double uz = tz * tz * (3.0 - 2.0 * tz);

    double c000 = hash3_to_unit(ix, iy, iz, seed);
    double c100 = hash3_to_unit(ix + 1, iy, iz, seed);
    double c010 = hash3_to_unit(ix, iy + 1, iz, seed);
    double c110 = hash3_to_unit(ix + 1, iy + 1, iz, seed);
    double c001 = hash3_to_unit(ix, iy, iz + 1, seed);
    double c101 = hash3_to_unit(ix + 1, iy, iz + 1, seed);
    double c011 = hash3_to_unit(ix, iy + 1, iz + 1, seed);
    double c111 = hash3_to_unit(ix + 1, iy + 1, iz + 1, seed);

    double x00 = lerp(c000, c100, ux);
    double x10 = lerp(c010, c110, ux);
    double x01 = lerp(c001, c101, ux);
    double x11 = lerp(c011, c111, ux);

    return lerp(lerp(x00, x10, uy), lerp(x01, x11, uy), uz);
}

static double fbm_3d(Vec3 p, uint32_t seed, int octaves) {
    double sum = 0.0;
    double amp = 0.5;
    double norm = 0.0;
    for (int i = 0; i < octaves; i++) {
        sum += amp * value_noise_3d(p, seed + (uint32_t)i * 1013u);
        norm += amp;
        p = v3_scale(p, 2.03);
        amp *= 0.5;
    }
    return (norm > 0.0) ? (sum / norm) : 0.0;
}

double disk_orbital_beta(double r) {
    /* Guard at and inside the photon sphere so circular velocity stays strictly subluminal. */
    double r_safe = !(r > BH_RPH + 1e-6) ? (BH_RPH + 1e-6) : r;
    return sqrt(1.0 / (r_safe - BH_RS));
}

double disk_doppler_g(Vec3 pos, Vec3 k_obs) {
    double r = v3_len(pos);
    double r_safe = !(r > BH_RPH + 1e-6) ? (BH_RPH + 1e-6) : r;
    double beta = disk_orbital_beta(r_safe);
    double gamma = 1.0 / sqrt(1.0 - beta * beta);
    double lapse = sqrt(1.0 - BH_RS / r_safe);

    /* Prograde Keplerian tangent around +Y: v_hat = normalize((0,1,0) x pos). */
    Vec3 v_hat = v3_norm(v3_cross(v3(0.0, 1.0, 0.0), pos));
    Vec3 k_hat = v3_norm(k_obs);
    double mu = v3_dot(v_hat, k_hat);
    double denom = gamma * (1.0 - beta * mu);
    return lapse / denom;
}

Vec3 disk_blackbody_rgb(double temp_k) {
    if (!isfinite(temp_k) || temp_k <= 0.0) {
        return v3(0.0, 0.0, 0.0);
    }

    double t = fmin(fmax(temp_k, 1000.0), 40000.0) / 100.0;
    double r, g, b;

    if (t <= 66.0) {
        r = 1.0;
        g = clamp01((99.4708025861 * log(t) - 161.1195681661) / 255.0);
        if (t <= 19.0) {
            b = 0.0;
        } else {
            b = clamp01((138.5177312231 * log(t - 10.0) - 305.0447927307) / 255.0);
        }
    } else {
        r = clamp01(329.698727446 * pow(t - 60.0, -0.1332047592) / 255.0);
        g = clamp01(288.1221695283 * pow(t - 60.0, -0.0755148492) / 255.0);
        b = 1.0;
    }

    /* Convert approximate sRGB chromaticity to linear light for HDR flux scaling. */
    return v3(pow(r, 2.2), pow(g, 2.2), pow(b, 2.2));
}

static double disk_shear_pattern(double r, double r_in, Vec3 pos) {
    double theta = atan2(pos.z, pos.x);
    double log_r = log(r / r_in);
    /* Sample 3D noise on sheared cylindrical coordinates to avoid any seam at theta = +-pi. */
    double shear = theta + 4.8 * log_r;
    Vec3 spiral_coord = v3(2.4 * cos(shear), 2.4 * sin(shear), 3.6 * log_r);
    double spiral = fbm_3d(spiral_coord, 0x13572468u, 3);

    Vec3 fine_coord = v3(6.0 * cos(shear * 2.0), 6.0 * sin(shear * 2.0), 8.5 * log_r);
    double fine = fbm_3d(fine_coord, 0x9abcdef0u, 2);

    double rings = 0.5 + 0.5 * sin(2.6 * r + 3.2 * spiral);
    return clamp01(0.45 * spiral + 0.30 * fine + 0.25 * rings);
}

void disk_sample(DiskHit hit, double r_in, double r_out, Vec3 *out_rgb, double *out_alpha) {
    if (!out_rgb || !out_alpha) {
        return;
    }
    if (!(r_in > BH_RS) || !(r_out > r_in) || !(hit.r >= r_in && hit.r <= r_out)) {
        *out_rgb = v3(0.0, 0.0, 0.0);
        *out_alpha = 0.0;
        return;
    }

    double r = hit.r;
    double x = r / r_in;
    /* Novikov-Thorne radial emissivity factor, normalized to 1.0 at its peak x = 49/36. */
    double nt = pow(x, -0.75) * pow(fmax(0.0, 1.0 - sqrt(1.0 / x)), 0.25);
    double nt_norm = fmin(1.0, nt / 0.488173);

    double span = r_out - r_in;
    double inner_taper = smoothstep(r_in, r_in + 0.08 * span, r);
    double outer_taper = 1.0 - smoothstep(r_out - 0.28 * span, r_out, r);
    double edge_taper = inner_taper * outer_taper;

    double band = disk_shear_pattern(r, r_in, hit.pos);
    double band_flux = 0.38 + 1.05 * band;
    double temp_local = (1500.0 + 2700.0 * nt_norm) * (0.86 + 0.28 * band);

    double g = disk_doppler_g(hit.pos, hit.k_obs);
    double g4 = g * g * g * g;
    Vec3 tint = disk_blackbody_rgb(g * temp_local);
    double radiance = 0.95 * nt_norm * band_flux * edge_taper * g4;

    *out_rgb = v3_scale(tint, radiance);
    *out_alpha = clamp01(pow(edge_taper, 0.4) * (0.85 + 0.14 * nt_norm) * (0.90 + 0.10 * band));
}

static void dir_to_cubemap(Vec3 d, int *out_face, double *out_u, double *out_v) {
    double ax = fabs(d.x);
    double ay = fabs(d.y);
    double az = fabs(d.z);

    if (ax >= ay && ax >= az) {
        *out_face = (d.x >= 0.0) ? 0 : 1;
        double inv = 1.0 / fmax(ax, 1e-12);
        *out_u = ((d.x >= 0.0) ? -d.z : d.z) * inv;
        *out_v = -d.y * inv;
    } else if (ay >= ax && ay >= az) {
        *out_face = (d.y >= 0.0) ? 2 : 3;
        double inv = 1.0 / fmax(ay, 1e-12);
        *out_u = d.x * inv;
        *out_v = ((d.y >= 0.0) ? d.z : -d.z) * inv;
    } else {
        *out_face = (d.z >= 0.0) ? 4 : 5;
        double inv = 1.0 / fmax(az, 1e-12);
        *out_u = ((d.z >= 0.0) ? d.x : -d.x) * inv;
        *out_v = -d.y * inv;
    }
}

static Vec3 star_layer(int face, double u, double v, int grid_n, double density,
                       double intensity, uint32_t seed) {
    double gx = (u * 0.5 + 0.5) * (double)grid_n;
    double gy = (v * 0.5 + 0.5) * (double)grid_n;
    if (gx < 0.0) gx = 0.0;
    if (gy < 0.0) gy = 0.0;
    int cx = (int)floor(gx);
    int cy = (int)floor(gy);
    if (cx >= grid_n) cx = grid_n - 1;
    if (cy >= grid_n) cy = grid_n - 1;

    double fx = gx - (double)cx;
    double fy = gy - (double)cy;

    double p = hash3_to_unit(cx, cy, face, seed);
    if (p > density) {
        return v3(0.0, 0.0, 0.0);
    }

    /* Keep star center and support radius strictly inside [0, 1]^2 to avoid cell-edge clipping. */
    double sx = 0.22 + 0.56 * hash3_to_unit(cx, cy, face, seed + 17u);
    double sy = 0.22 + 0.56 * hash3_to_unit(cx, cy, face, seed + 31u);
    double dx = fx - sx;
    double dy = fy - sy;
    double dist2 = dx * dx + dy * dy;
    double r_star = 0.055 + 0.045 * hash3_to_unit(cx, cy, face, seed + 53u);
    double r_max = 2.0 * r_star;
    if (dist2 >= r_max * r_max) {
        return v3(0.0, 0.0, 0.0);
    }

    double profile = exp(-dist2 / (r_star * r_star * 0.35)) * (1.0 - sqrt(dist2) / r_max);
    double mag = 0.4 + 0.6 * hash3_to_unit(cx, cy, face, seed + 79u);
    double temp = 3400.0 + 10000.0 * hash3_to_unit(cx, cy, face, seed + 97u);
    Vec3 tint = disk_blackbody_rgb(temp);
    return v3_scale(tint, intensity * mag * profile);
}

Vec3 sky_sample(Vec3 dir) {
    if (!isfinite(v3_len2(dir))) {
        return v3(0.0, 0.0, 0.0);
    }
    Vec3 d = v3_norm(dir);
    if (!(v3_len2(d) >= 1e-12)) {
        return v3(0.0, 0.0, 0.0);
    }

    /* Tilted galactic plane creates an atmospheric band that bends into Einstein rings. */
    Vec3 gal_pole = v3_norm(v3(0.28, 0.86, -0.42));
    double b_lat = v3_dot(d, gal_pole);
    double gal_band = exp(-26.0 * b_lat * b_lat);
    double dust = fbm_3d(v3_scale(d, 4.2), 0x42424242u, 4);
    double rift = smoothstep(0.35, 0.72, fbm_3d(v3_scale(d, 7.5), 0x89898989u, 3));

    Vec3 deep_bg = v3(0.002, 0.003, 0.007);
    Vec3 warm_cloud = v3(0.11, 0.075, 0.045);
    Vec3 cool_cloud = v3(0.03, 0.045, 0.09);
    Vec3 gal_color = v3_add(v3_scale(warm_cloud, dust * (1.0 - 0.55 * rift)),
                            v3_scale(cool_cloud, 0.6 + 0.4 * (1.0 - dust)));
    Vec3 sky = v3_add(deep_bg, v3_scale(gal_color, gal_band));

    int face = 0;
    double u = 0.0;
    double v = 0.0;
    dir_to_cubemap(d, &face, &u, &v);

    double gal_boost = 1.0 + 1.4 * gal_band;
    sky = v3_add(sky, star_layer(face, u, v, 115, 0.085 * gal_boost, 0.85, 0x11111111u));
    sky = v3_add(sky, star_layer(face, u, v, 52, 0.045 * gal_boost, 1.85, 0x22222222u));
    sky = v3_add(sky, star_layer(face, u, v, 22, 0.025, 3.60, 0x33333333u));

    return sky;
}
