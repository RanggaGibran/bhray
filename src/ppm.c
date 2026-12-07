#include "ppm.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static double clamp01(double x) {
    /* !(x > 0.0) also catches NaN and -Inf without passing them through. */
    if (!(x > 0.0)) {
        return 0.0;
    }
    if (x >= 1.0) {
        return 1.0;
    }
    return x;
}

static double aces_channel(double x) {
    if (!(x > 0.0)) {
        return 0.0;
    }
    /* Saturated high inputs avoid Inf/Inf NaN in the rational curve. */
    if (isinf(x) || x >= 1e6) {
        return 1.0;
    }
    /* Narkowicz (2015) ACES filmic approximation. */
    double num = x * (2.51 * x + 0.03);
    double den = x * (2.43 * x + 0.59) + 0.14;
    return clamp01(num / den);
}

static double linear_to_srgb(double c) {
    c = clamp01(c);
    /* IEC 61966-2-1 exact piecewise sRGB transfer function. */
    if (c <= 0.0031308) {
        return 12.92 * c;
    }
    return clamp01(1.055 * pow(c, 1.0 / 2.4) - 0.055);
}

Vec3 tone_aces_srgb(Vec3 hdr, double exposure) {
    if (!isfinite(exposure) || exposure <= 0.0) {
        return v3(0.0, 0.0, 0.0);
    }
    return v3(
        linear_to_srgb(aces_channel(hdr.x * exposure)),
        linear_to_srgb(aces_channel(hdr.y * exposure)),
        linear_to_srgb(aces_channel(hdr.z * exposure))
    );
}

static void pixel_to_rgb8(Vec3 hdr, double exposure, unsigned char out[3]) {
    Vec3 srgb = tone_aces_srgb(hdr, exposure);
    out[0] = (unsigned char)(int)(clamp01(srgb.x) * 255.0 + 0.5);
    out[1] = (unsigned char)(int)(clamp01(srgb.y) * 255.0 + 0.5);
    out[2] = (unsigned char)(int)(clamp01(srgb.z) * 255.0 + 0.5);
}

int ppm_write_rgb(const char *path, int width, int height, const Vec3 *hdr_pixels, double exposure) {
    if (path == NULL || hdr_pixels == NULL || width <= 0 || height <= 0) {
        return -1;
    }
    if ((size_t)width > SIZE_MAX / 3u || (size_t)height > SIZE_MAX / (size_t)width) {
        return -1;
    }

    size_t row_bytes = (size_t)width * 3u;
    unsigned char *row = malloc(row_bytes);
    if (row == NULL) {
        return -1;
    }

    FILE *fp = fopen(path, "wb");
    if (fp == NULL) {
        free(row);
        return -1;
    }

    if (fprintf(fp, "P6\n%d %d\n255\n", width, height) < 0) {
        free(row);
        fclose(fp);
        return -1;
    }

    for (int y = 0; y < height; y++) {
        size_t row_off = (size_t)y * (size_t)width;
        for (int x = 0; x < width; x++) {
            pixel_to_rgb8(hdr_pixels[row_off + (size_t)x], exposure, &row[(size_t)x * 3u]);
        }
        if (fwrite(row, 1, row_bytes, fp) != row_bytes) {
            free(row);
            fclose(fp);
            return -1;
        }
    }

    free(row);
    if (fclose(fp) != 0) {
        return -1;
    }
    return 0;
}

int ppm_fprint_ansi(FILE *out, int width, int height, const Vec3 *hdr_pixels, double exposure) {
    if (out == NULL || hdr_pixels == NULL || width <= 0 || height <= 0) {
        return -1;
    }
    if ((size_t)height > SIZE_MAX / (size_t)width) {
        return -1;
    }

    for (size_t y = 0; y < (size_t)height; y += 2) {
        size_t top_off = y * (size_t)width;
        int has_bottom = (y + 1 < (size_t)height);
        size_t bot_off = has_bottom ? (y + 1) * (size_t)width : 0u;

        for (int x = 0; x < width; x++) {
            unsigned char top[3];
            pixel_to_rgb8(hdr_pixels[top_off + (size_t)x], exposure, top);
            if (has_bottom) {
                unsigned char bot[3];
                pixel_to_rgb8(hdr_pixels[bot_off + (size_t)x], exposure, bot);
                if (fprintf(out, "\x1b[38;2;%u;%u;%u;48;2;%u;%u;%um▀",
                            top[0], top[1], top[2], bot[0], bot[1], bot[2]) < 0) {
                    return -1;
                }
            } else {
                if (fprintf(out, "\x1b[38;2;%u;%u;%u;49m▀", top[0], top[1], top[2]) < 0) {
                    return -1;
                }
            }
        }
        if (fprintf(out, "\x1b[0m\n") < 0) {
            return -1;
        }
    }
    if (fflush(out) != 0) {
        return -1;
    }
    return 0;
}

void ppm_print_ansi(int width, int height, const Vec3 *hdr_pixels, double exposure) {
    (void)ppm_fprint_ansi(stdout, width, height, hdr_pixels, exposure);
}
