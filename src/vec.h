#ifndef BHRAY_VEC_H
#define BHRAY_VEC_H

#include <math.h>

typedef struct {
    double x, y, z;
} Vec3;

static inline Vec3 v3(double x, double y, double z) {
    return (Vec3){x, y, z};
}

static inline Vec3 v3_add(Vec3 a, Vec3 b) {
    return v3(a.x + b.x, a.y + b.y, a.z + b.z);
}

static inline Vec3 v3_sub(Vec3 a, Vec3 b) {
    return v3(a.x - b.x, a.y - b.y, a.z - b.z);
}

static inline Vec3 v3_scale(Vec3 a, double s) {
    return v3(a.x * s, a.y * s, a.z * s);
}

static inline double v3_dot(Vec3 a, Vec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static inline Vec3 v3_cross(Vec3 a, Vec3 b) {
    return v3(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    );
}

static inline double v3_len2(Vec3 a) {
    return v3_dot(a, a);
}

static inline double v3_len(Vec3 a) {
    return sqrt(v3_len2(a));
}

static inline Vec3 v3_norm(Vec3 a) {
    double len = v3_len(a);
    if (len > 1e-30) {
        return v3_scale(a, 1.0 / len);
    }
    return v3(0.0, 0.0, 0.0);
}

#endif /* BHRAY_VEC_H */
