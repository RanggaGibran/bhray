#include "render.h"
#include "disk.h"
#include "metric.h"
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static const double BH_DISK_OUT = 18.0;
static const double BH_PI = 3.14159265358979323846;

typedef struct {
    Vec3 r0;
    Vec3 forward;
    Vec3 right;
    Vec3 up;
    double half_w;
    double half_h;
} CameraFrame;

typedef struct {
    const RenderConfig *cfg;
    const CameraFrame *cam;
    Vec3 *out_hdr;
    int y_start;
    int y_end;
} RenderTask;

static void set_error(char *err_buf, size_t err_cap, const char *msg) {
    if (err_buf != NULL && err_cap > 0) {
        snprintf(err_buf, err_cap, "%s", msg);
    }
}

RenderConfig render_default_config(void) {
    RenderConfig cfg;
    cfg.width = 1280;
    cfg.height = 720;
    cfg.samples = 4;
    cfg.threads = 4;
    cfg.preview = 0;
    cfg.dist = 26.0;
    cfg.tilt_deg = 82.0;
    cfg.azim_deg = 0.0;
    cfg.fov_deg = 45.0;
    cfg.exposure = 1.0;
    cfg.out_path = "blackhole.ppm";
    return cfg;
}

int render_validate_config(const RenderConfig *cfg, char *err_buf, size_t err_cap) {
    if (cfg == NULL) {
        set_error(err_buf, err_cap, "render config must not be NULL");
        return -1;
    }
    if (cfg->width <= 0 || cfg->height <= 0) {
        set_error(err_buf, err_cap, "width and height must be positive");
        return -1;
    }
    if ((size_t)cfg->width > SIZE_MAX / (size_t)cfg->height / sizeof(Vec3)) {
        set_error(err_buf, err_cap, "image dimensions exceed addressable memory");
        return -1;
    }
    if (cfg->samples <= 0) {
        set_error(err_buf, err_cap, "samples must be >= 1");
        return -1;
    }
    if (cfg->threads <= 0) {
        set_error(err_buf, err_cap, "threads must be >= 1");
        return -1;
    }
    if (!isfinite(cfg->dist) || cfg->dist <= 2.1) {
        set_error(err_buf, err_cap, "camera distance must be finite and > 2.1M");
        return -1;
    }
    if (!isfinite(cfg->tilt_deg)) {
        set_error(err_buf, err_cap, "tilt angle must be finite");
        return -1;
    }
    if (!isfinite(cfg->azim_deg)) {
        set_error(err_buf, err_cap, "azimuth angle must be finite");
        return -1;
    }
    if (!isfinite(cfg->fov_deg) || cfg->fov_deg <= 0.0 || cfg->fov_deg >= 179.0) {
        set_error(err_buf, err_cap, "fov must be finite and in (0, 179) degrees");
        return -1;
    }
    if (!isfinite(cfg->exposure) || cfg->exposure <= 0.0) {
        set_error(err_buf, err_cap, "exposure must be finite and > 0");
        return -1;
    }
    return 0;
}

static CameraFrame build_camera_frame(const RenderConfig *cfg) {
    CameraFrame cam;
    double tilt_rad = cfg->tilt_deg * (BH_PI / 180.0);
    double azim_rad = cfg->azim_deg * (BH_PI / 180.0);
    double sin_tilt = sin(tilt_rad);
    cam.r0 = v3(cfg->dist * sin_tilt * sin(azim_rad),
                cfg->dist * cos(tilt_rad),
                cfg->dist * sin_tilt * cos(azim_rad));
    cam.forward = v3_norm(v3_scale(cam.r0, -1.0));

    Vec3 up_ref = v3(0.0, 1.0, 0.0);
    /* Fall back away from +Y at the poles while preserving azimuth orientation. */
    if (v3_len(v3_cross(cam.forward, up_ref)) < 1e-6) {
        up_ref = v3(-sin(azim_rad), 0.0, -cos(azim_rad));
    }
    cam.right = v3_norm(v3_cross(cam.forward, up_ref));
    cam.up = v3_norm(v3_cross(cam.right, cam.forward));

    cam.half_h = tan(0.5 * cfg->fov_deg * (BH_PI / 180.0));
    cam.half_w = cam.half_h * ((double)cfg->width / (double)cfg->height);
    return cam;
}

static uint32_t splitmix32(uint32_t x) {
    x += 0x9e3779b9u;
    x = (x ^ (x >> 16)) * 0x85ebca6bu;
    x = (x ^ (x >> 13)) * 0xc2b2ae35u;
    return x ^ (x >> 16);
}

static double sample_unit_hash(int x, int y, int s, uint32_t axis) {
    uint32_t h = splitmix32((uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^
                            (uint32_t)s * 83492791u ^ axis * 2654435761u);
    return ((double)(h & 0x00ffffffu) + 0.5) / (double)0x01000000u;
}

static void subpixel_offset(int x, int y, int s, int samples, double *ox, double *oy) {
    if (samples == 1) {
        *ox = 0.5;
        *oy = 0.5;
        return;
    }

    int grid = 1;
    while ((long long)(grid + 1) * (long long)(grid + 1) <= (long long)samples) {
        grid++;
    }
    if (grid * grid == samples) {
        int gx = s % grid;
        int gy = s / grid;
        *ox = ((double)gx + sample_unit_hash(x, y, s, 1u)) / (double)grid;
        *oy = ((double)gy + sample_unit_hash(x, y, s, 2u)) / (double)grid;
        return;
    }

    double shift_y = sample_unit_hash(x, y, 0, 2u);
    *ox = ((double)s + sample_unit_hash(x, y, s, 1u)) / (double)samples;
    *oy = fmod(shift_y + (double)s * 0.6180339887498949, 1.0);
}

static Vec3 trace_sample_radiance(const CameraFrame *cam, double ndc_x, double ndc_y) {
    Vec3 offset = v3_add(v3_scale(cam->right, ndc_x * cam->half_w),
                         v3_scale(cam->up, ndc_y * cam->half_h));
    Vec3 d0 = v3_norm(v3_add(cam->forward, offset));
    TraceResult res = metric_trace_ray(cam->r0, d0, BH_ISCO, BH_DISK_OUT);

    Vec3 accum = v3(0.0, 0.0, 0.0);
    double transmittance = 1.0;

    for (int i = 0; i < res.hit_count; i++) {
        Vec3 disk_rgb = v3(0.0, 0.0, 0.0);
        double alpha = 0.0;
        disk_sample(res.hits[i], BH_ISCO, BH_DISK_OUT, &disk_rgb, &alpha);
        accum = v3_add(accum, v3_scale(disk_rgb, transmittance * alpha));
        transmittance *= (1.0 - alpha);
        if (transmittance <= 1e-4) {
            break;
        }
    }

    if (!res.captured && transmittance > 1e-4) {
        Vec3 sky = sky_sample(res.escape_dir);
        accum = v3_add(accum, v3_scale(sky, transmittance));
    }
    return accum;
}

static Vec3 render_pixel(const RenderConfig *cfg, const CameraFrame *cam, int x, int y) {
    Vec3 sum = v3(0.0, 0.0, 0.0);
    for (int s = 0; s < cfg->samples; s++) {
        double ox = 0.5;
        double oy = 0.5;
        subpixel_offset(x, y, s, cfg->samples, &ox, &oy);
        double ndc_x = 2.0 * ((double)x + ox) / (double)cfg->width - 1.0;
        double ndc_y = 1.0 - 2.0 * ((double)y + oy) / (double)cfg->height;
        sum = v3_add(sum, trace_sample_radiance(cam, ndc_x, ndc_y));
    }
    return v3_scale(sum, 1.0 / (double)cfg->samples);
}

static void *render_worker(void *arg) {
    RenderTask *task = (RenderTask *)arg;
    int w = task->cfg->width;
    for (int y = task->y_start; y < task->y_end; y++) {
        Vec3 *row = task->out_hdr + (size_t)y * (size_t)w;
        for (int x = 0; x < w; x++) {
            row[x] = render_pixel(task->cfg, task->cam, x, y);
        }
    }
    return NULL;
}

int render_scene(const RenderConfig *cfg, Vec3 *out_hdr) {
    if (out_hdr == NULL || render_validate_config(cfg, NULL, 0) != 0) {
        return -1;
    }

    CameraFrame cam = build_camera_frame(cfg);
    int workers = (cfg->threads < cfg->height) ? cfg->threads : cfg->height;
    if (workers <= 1) {
        RenderTask task = {cfg, &cam, out_hdr, 0, cfg->height};
        render_worker(&task);
        return 0;
    }

    RenderTask *tasks = calloc((size_t)workers, sizeof(RenderTask));
    pthread_t *tids = calloc((size_t)(workers - 1), sizeof(pthread_t));
    if (tasks == NULL || tids == NULL) {
        free(tasks);
        free(tids);
        return -1;
    }

    for (int i = 0; i < workers; i++) {
        tasks[i].cfg = cfg;
        tasks[i].cam = &cam;
        tasks[i].out_hdr = out_hdr;
        tasks[i].y_start = (int)(((long long)i * cfg->height) / workers);
        tasks[i].y_end = (int)(((long long)(i + 1) * cfg->height) / workers);
    }

    int spawned = 0;
    int status = 0;
    for (int i = 1; i < workers; i++) {
        if (pthread_create(&tids[i - 1], NULL, render_worker, &tasks[i]) != 0) {
            status = -1;
            break;
        }
        spawned++;
    }

    if (status == 0) {
        render_worker(&tasks[0]);
    }
    for (int i = 0; i < spawned; i++) {
        if (pthread_join(tids[i], NULL) != 0) {
            status = -1;
        }
    }

    free(tasks);
    free(tids);
    return status;
}
