# bhray

Black hole raytracer written in C11. Integrates null geodesics in Schwarzschild spacetime on the CPU and renders a thin Keplerian accretion disk with gravitational lensing, Doppler beaming, and a procedural starfield.

![Black hole render at 26M, 82 deg tilt](screenshots/blackhole_main.png)

![Angled close-up render at 22M, 70 deg tilt](screenshots/blackhole_angled.png)

## Build and run

Requires a C11 compiler, `libm`, POSIX `pthreads`, and GNU `make`.

```bash
make
./bhray -w 1280 -h 720 -s 4 -o blackhole.ppm
```

Terminal preview with 24-bit ANSI half-blocks:

```bash
./bhray -w 120 -h 36 -s 1 --preview
```

Run tests:

```bash
make test
```

## How it works

Geodesics are integrated in each ray's orbital plane in geometric units (`G = c = M = 1`, `r_s = 2M`, photon sphere at `3M`, ISCO at `6M`) using RK4 on $u(\phi) = 1/r(\phi)$:

$$\frac{d^2 u}{d\phi^2} = \frac{3}{2} r_s u^2 - u$$

Equatorial plane crossings (`y = 0`) are refined with 8-step bisection up to 4 hits per ray (`src/metric.c`) to capture secondary lensed images around the shadow.

The accretion disk spans `[6M, 18M]` (`src/disk.c`) using a Novikov-Thorne radial emissivity profile, sheared 3D spiral noise, gravitational redshift, and relativistic Doppler shift ($T_{\text{obs}} = g\,T_{\text{em}}$, $I_{\text{obs}} = g^4\,I_{\text{em}}$). Rays that escape hit a tilted galactic band and cubemap starfield.

Pixels are supersampled deterministically across worker `pthreads` (`src/render.c`), tone-mapped with Narkowicz's ACES filmic curve and sRGB transfer (`src/ppm.c`), and written as binary P6 `.ppm`. On macOS, `make screenshots` renders the two example PNGs via `sips`.

## CLI options

```text
Usage: ./bhray [options]

  -w <px>            Image width in pixels (default: 1280)
  -h <px>            Image height in pixels (default: 720)
  -s <n>             Samples per pixel (default: 4)
  -o <path>          Output P6 PPM file path (default: blackhole.ppm)
  --dist <M>         Camera radial distance in M (default: 26.0)
  --tilt <deg>       Polar inclination in degrees (default: 82.0)
  --fov <deg>        Vertical field of view in degrees (default: 45.0)
  --threads <n>      POSIX worker threads (default: 4)
  --exposure <val>   ACES filmic exposure scale (default: 1.00)
  --preview          Print 24-bit ANSI half-block preview to stdout
  --help             Show usage and exit
```

Example:

```bash
./bhray -w 1280 -h 720 -s 4 --tilt 70 --dist 22 --threads 8 -o angled.ppm
```

## License

[MIT](LICENSE)
