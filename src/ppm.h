#ifndef BHRAY_PPM_H
#define BHRAY_PPM_H

#include <stdio.h>
#include "vec.h"

Vec3 tone_aces_srgb(Vec3 hdr, double exposure);
int ppm_write_rgb(const char *path, int width, int height, const Vec3 *hdr_pixels, double exposure);
int ppm_fprint_ansi(FILE *out, int width, int height, const Vec3 *hdr_pixels, double exposure);
void ppm_print_ansi(int width, int height, const Vec3 *hdr_pixels, double exposure);

#endif /* BHRAY_PPM_H */
