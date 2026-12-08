#ifndef BHRAY_RENDER_H
#define BHRAY_RENDER_H

#include <stddef.h>
#include "vec.h"

typedef struct {
    int width;
    int height;
    int samples;
    int threads;
    int preview;
    double dist;
    double tilt_deg;
    double azim_deg;
    double fov_deg;
    double exposure;
    const char *out_path;
} RenderConfig;

RenderConfig render_default_config(void);
int render_validate_config(const RenderConfig *cfg, char *err_buf, size_t err_cap);
int render_scene(const RenderConfig *cfg, Vec3 *out_hdr);

#endif /* BHRAY_RENDER_H */
