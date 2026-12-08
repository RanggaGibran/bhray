#include "ppm.h"
#include "render.h"
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void print_usage(const char *prog) {
    RenderConfig def = render_default_config();
    printf(
        "Usage: %s [options]\n"
        "\n"
        "Options:\n"
        "  -w <px>            Image width in pixels (default: %d)\n"
        "  -h <px>            Image height in pixels (default: %d)\n"
        "  -s <n>             Samples per pixel (default: %d)\n"
        "  -o <path>          Output P6 PPM file path (default: %s)\n"
        "  --dist <M>         Camera radial distance in M (default: %.1f)\n"
        "  --tilt <deg>       Polar inclination in degrees (default: %.1f)\n"
        "  --azim <deg>       Orbital azimuth angle in degrees (default: %.1f)\n"
        "  --fov <deg>        Vertical field of view in degrees (default: %.1f)\n"
        "  --threads <n>      POSIX worker threads (default: %d)\n"
        "  --exposure <val>   ACES filmic exposure scale (default: %.2f)\n"
        "  --preview          Print 24-bit ANSI half-block preview to stdout\n"
        "  --help             Show this help message and exit\n",
        prog, def.width, def.height, def.samples, def.out_path,
        def.dist, def.tilt_deg, def.azim_deg, def.fov_deg, def.threads, def.exposure
    );
}

static int parse_int_arg(const char *arg, int *out) {
    if (arg == NULL || arg[0] == '\0' || isspace((unsigned char)arg[0])) {
        return -1;
    }
    errno = 0;
    char *end = NULL;
    long val = strtol(arg, &end, 10);
    if (errno != 0 || end == arg || *end != '\0' || val < INT_MIN || val > INT_MAX) {
        return -1;
    }
    *out = (int)val;
    return 0;
}

static int parse_double_arg(const char *arg, double *out) {
    if (arg == NULL || arg[0] == '\0' || isspace((unsigned char)arg[0])) {
        return -1;
    }
    const char *num = (arg[0] == '+' || arg[0] == '-') ? arg + 1 : arg;
    if (num[0] == '0' && (num[1] == 'x' || num[1] == 'X')) {
        return -1;
    }
    errno = 0;
    char *end = NULL;
    double val = strtod(arg, &end);
    if (errno != 0 || end == arg || *end != '\0' || !isfinite(val)) {
        return -1;
    }
    *out = val;
    return 0;
}

static const char *next_arg(int *idx, int argc, char **argv, const char *flag) {
    if (*idx + 1 >= argc) {
        fprintf(stderr, "bhray: missing value for %s\n", flag);
        return NULL;
    }
    return argv[++(*idx)];
}

static int parse_args(int argc, char **argv, RenderConfig *cfg, int *out_set, int *show_help) {
    struct { const char *flag; int *dst; } int_opts[] = {
        {"-w", &cfg->width},
        {"-h", &cfg->height},
        {"-s", &cfg->samples},
        {"--threads", &cfg->threads},
    };
    struct { const char *flag; double *dst; } dbl_opts[] = {
        {"--dist", &cfg->dist},
        {"--tilt", &cfg->tilt_deg},
        {"--azim", &cfg->azim_deg},
        {"--fov", &cfg->fov_deg},
        {"--exposure", &cfg->exposure},
    };

    for (int i = 1; i < argc; i++) {
        const char *arg = argv[i];
        if (strcmp(arg, "--help") == 0) {
            *show_help = 1;
            return 0;
        }
        if (strcmp(arg, "--preview") == 0) {
            cfg->preview = 1;
            continue;
        }
        if (strcmp(arg, "-o") == 0) {
            const char *val = next_arg(&i, argc, argv, arg);
            if (val == NULL) {
                return -1;
            }
            cfg->out_path = val;
            *out_set = 1;
            continue;
        }

        int matched = 0;
        for (size_t k = 0; k < sizeof(int_opts) / sizeof(int_opts[0]); k++) {
            if (strcmp(arg, int_opts[k].flag) == 0) {
                const char *val = next_arg(&i, argc, argv, arg);
                if (val == NULL) {
                    return -1;
                }
                if (parse_int_arg(val, int_opts[k].dst) != 0) {
                    fprintf(stderr, "bhray: invalid integer for %s\n", arg);
                    return -1;
                }
                matched = 1;
                break;
            }
        }
        if (matched) {
            continue;
        }

        for (size_t k = 0; k < sizeof(dbl_opts) / sizeof(dbl_opts[0]); k++) {
            if (strcmp(arg, dbl_opts[k].flag) == 0) {
                const char *val = next_arg(&i, argc, argv, arg);
                if (val == NULL) {
                    return -1;
                }
                if (parse_double_arg(val, dbl_opts[k].dst) != 0) {
                    fprintf(stderr, "bhray: invalid number for %s\n", arg);
                    return -1;
                }
                matched = 1;
                break;
            }
        }
        if (!matched) {
            fprintf(stderr, "bhray: unknown argument '%s'\n", arg);
            return -1;
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    const char *prog = (argc > 0 && argv[0] != NULL) ? argv[0] : "bhray";
    RenderConfig cfg = render_default_config();
    int out_set = 0;
    int show_help = 0;

    if (parse_args(argc, argv, &cfg, &out_set, &show_help) != 0) {
        fprintf(stderr, "Run '%s --help' for usage.\n", prog);
        return 1;
    }
    if (show_help) {
        print_usage(prog);
        return 0;
    }

    char err_buf[256];
    if (render_validate_config(&cfg, err_buf, sizeof(err_buf)) != 0) {
        fprintf(stderr, "bhray: invalid configuration: %s\n", err_buf);
        return 1;
    }

    int write_ppm = (!cfg.preview || out_set);
    if (write_ppm && (cfg.out_path == NULL || cfg.out_path[0] == '\0')) {
        fprintf(stderr, "bhray: output path must not be empty\n");
        return 1;
    }

    size_t pixel_count = (size_t)cfg.width * (size_t)cfg.height;
    Vec3 *hdr = calloc(pixel_count, sizeof(Vec3));
    if (hdr == NULL) {
        fprintf(stderr, "bhray: failed to allocate %zu pixels\n", pixel_count);
        return 1;
    }

    if (render_scene(&cfg, hdr) != 0) {
        fprintf(stderr, "bhray: render failed\n");
        free(hdr);
        return 1;
    }

    if (write_ppm) {
        if (ppm_write_rgb(cfg.out_path, cfg.width, cfg.height, hdr, cfg.exposure) != 0) {
            fprintf(stderr, "bhray: failed to write '%s'\n", cfg.out_path);
            free(hdr);
            return 1;
        }
        fprintf(stderr, "Rendered %dx%d (%d spp, %d threads) -> %s\n",
                cfg.width, cfg.height, cfg.samples, cfg.threads, cfg.out_path);
    }

    if (cfg.preview) {
        ppm_print_ansi(cfg.width, cfg.height, hdr, cfg.exposure);
    }

    free(hdr);
    return 0;
}
