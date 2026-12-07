#ifndef BHRAY_METRIC_H
#define BHRAY_METRIC_H

#include "vec.h"

#define BH_RS 2.0
#define BH_RPH 3.0
#define BH_ISCO 6.0
#define BH_MAX_HITS 4

typedef struct {
    double r, phi;
    Vec3 pos, k_obs;
    double b;
} DiskHit;

typedef struct {
    int captured;
    int hit_count;
    DiskHit hits[BH_MAX_HITS];
    Vec3 escape_dir;
    double max_hamiltonian_err;
} TraceResult;

double metric_hamiltonian(double u, double du);
TraceResult metric_trace_ray(Vec3 r0, Vec3 d0, double r_disk_in, double r_disk_out);

#endif /* BHRAY_METRIC_H */
