# bhray

Black hole raytracer written in C11. Integrates null geodesics in Schwarzschild spacetime on the CPU and renders a thin Keplerian accretion disk with gravitational lensing, Doppler beaming, and a procedural starfield.

![360 degree orbital flyaround](screenshots/blackhole_orbit.gif)

*`make gif` (`720x405`, 60 frames, `--dist 36 --fov 46`, `--azim` 0°–360°, `--tilt` 80° ± 5°) — full 360° camera orbit showing background stars and the galactic dust band stretching around the shadow.*

## Renders

### Default view (`26M`, `82°` tilt)

`./bhray -w 1280 -h 720 -s 4 -o blackhole.ppm` — grazing view `8°` above the disk plane, showing the circular photon-ring shadow, primary and secondary lensed disk arches, and left/right relativistic Doppler beaming.

![Black hole render at 26M, 82 deg tilt](screenshots/blackhole_main.png)

### Angled close-up (`22M`, `70°` tilt)

`./bhray -w 1280 -h 720 -s 4 --tilt 70 --dist 22 -o angled.ppm` — closer `20°` elevated perspective highlighting the inner ISCO boundary (`6M`), sheared spiral disk structure, and secondary photon ring.

![Angled close-up render at 22M, 70 deg tilt](screenshots/blackhole_angled.png)

## Quick start

Requires a C11 compiler, `libm`, POSIX `pthreads`, and GNU `make` (plus `ffmpeg` for `make gif` and macOS `sips` for `make screenshots`).

```bash
make
./bhray -w 1280 -h 720 -s 4 -o blackhole.ppm
```

Example output:

```text
cc -std=c11 -Wall -Wextra -Werror -O2 -Isrc -o bhray src/main.c src/disk.c src/metric.c src/ppm.c src/render.c -lm -lpthread
Rendered 1280x720 (4 spp, 4 threads) -> blackhole.ppm
```

Convert `.ppm` to `.png` on macOS (or with `ffmpeg -i blackhole.ppm blackhole.png` on Linux):

```bash
sips -s format png blackhole.ppm --out blackhole.png
```

Preview directly in a 24-bit color terminal, or render the 360° orbit GIF (`screenshots/blackhole_orbit.gif`):

```bash
./bhray -w 120 -h 36 -s 1 --preview
make gif
```

## Tests & verification

Run the full physics, optics, I/O, and renderer test suite:

```bash
make test
```

Example output:

```text
cc -std=c11 -Wall -Wextra -Werror -O2 -Isrc -o test_physics tests/test_physics.c src/disk.c src/metric.c src/ppm.c src/render.c -lm -lpthread
./test_physics
All physics tests passed.
```

Run with sanitizers (`-fsanitize=address,undefined`, or `-fsanitize=undefined` via `SANFLAGS` if your macOS clang runtime lacks ASan init support):

```bash
make test-san
make test-san SANFLAGS="-std=c11 -Wall -Wextra -Werror -g -O1 -fsanitize=undefined"
```

What [`tests/test_physics.c`](tests/test_physics.c) verifies:
- **Geodesic invariants:** exact radial capture/escape, conserved null-geodesic Hamiltonian ($\Delta\mathcal{H}/\mathcal{H} < 10^{-6}$), critical impact parameter bifurcation around $b_c = 3\sqrt{3}\,M$, weak-field and 2nd-order post-Newtonian Einstein deflection ($\frac{4M}{b} + \frac{15\pi M^2}{4b^2}$), equatorial camera crossing, and multi-orbit hit capping (`BH_MAX_HITS = 4`).
- **Disk optics & safety:** ISCO orbital speed ($\beta(6M) = 0.5$), prograde Doppler asymmetry ($g_{\text{left}} > 1 > g_{\text{right}}$), finite blackbody/skybox outputs, and `NaN`/`Inf` input guards.
- **Renderer & serialization:** ACES/sRGB tone-mapping bounds, P6 `.ppm` and 24-bit ANSI half-block output, invalid config rejection, bit-exact `pthreads` determinism across thread counts (`threads > height`), central shadow luminance, left/right Doppler brightness asymmetry, and $360^\circ$ azimuth wrap / polar camera stability.

## How it works

Geodesics are integrated in each ray's orbital plane in geometric units (`G = c = M = 1`, `r_s = 2M`, photon sphere at `3M`, ISCO at `6M`) using RK4 on $u(\phi) = 1/r(\phi)$:

$$\frac{d^2 u}{d\phi^2} = \frac{3}{2} r_s u^2 - u$$

Equatorial plane crossings (`y = 0`) are refined with 8-step bisection up to 4 hits per ray (`src/metric.c`) to capture secondary lensed images around the shadow.

The accretion disk spans `[6M, 18M]` (`src/disk.c`) using a Novikov-Thorne radial profile, sheared 3D spiral noise, gravitational redshift, and relativistic Doppler shift ($T_{\text{obs}} = g\,T_{\text{em}}$, $I_{\text{obs}} = g^4\,I_{\text{em}}$). Rays that escape hit a tilted galactic band and cubemap starfield.

Pixels are supersampled deterministically across worker `pthreads` (`src/render.c`), tone-mapped with Narkowicz's ACES filmic curve and sRGB transfer (`src/ppm.c`), and written as binary P6 `.ppm`.

## Project layout

```text
Makefile                    Build, test, sanitizer, screenshot, and GIF targets
src/
  vec.h                     Inline 3D vector math
  metric.h / metric.c       Schwarzschild null-geodesic RK4 integrator
  disk.h   / disk.c         Keplerian disk, Doppler shift, and procedural skybox
  ppm.h    / ppm.c          ACES/sRGB tone mapping, P6 PPM writer, ANSI preview
  render.h / render.c       Camera basis, deterministic SSAA, pthreads renderer
  main.c                    CLI flag parsing and entry point
tests/
  test_physics.c            16 physics, optics, I/O, and render verification tests
screenshots/
  blackhole_orbit.gif       360 deg orbital flyaround (720x405, 60 frames)
  blackhole_main.png        Default equatorial-grazing render (26M, 82 deg tilt)
  blackhole_angled.png      Angled close-up render (22M, 70 deg tilt)
```

## CLI options

```text
Usage: ./bhray [options]

  -w <px>            Image width in pixels (default: 1280)
  -h <px>            Image height in pixels (default: 720)
  -s <n>             Samples per pixel (default: 4)
  -o <path>          Output P6 PPM file path (default: blackhole.ppm)
  --dist <M>         Camera radial distance in M (default: 26.0)
  --tilt <deg>       Polar inclination in degrees (default: 82.0)
  --azim <deg>       Orbital azimuth angle in degrees (default: 0.0)
  --fov <deg>        Vertical field of view in degrees (default: 45.0)
  --threads <n>      POSIX worker threads (default: 4)
  --exposure <val>   ACES filmic exposure scale (default: 1.00)
  --preview          Print 24-bit ANSI half-block preview to stdout
  --help             Show this help message and exit
```

Examples:

```bash
./bhray -w 1280 -h 720 -s 4 --tilt 70 --dist 22 --threads 8 -o angled.ppm
./bhray -w 1280 -h 720 -s 4 --dist 36 --fov 46 --azim 90 -o side_view.ppm
```

## License

[MIT](LICENSE)
