#ifndef BHRAY_DISK_H
#define BHRAY_DISK_H

#include "metric.h"
#include "vec.h"

double disk_orbital_beta(double r);
double disk_doppler_g(Vec3 pos, Vec3 k_obs);
Vec3 disk_blackbody_rgb(double temp_k);
void disk_sample(DiskHit hit, double r_in, double r_out, Vec3 *out_rgb, double *out_alpha);
Vec3 sky_sample(Vec3 dir);

#endif /* BHRAY_DISK_H */
