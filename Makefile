CC ?= cc
CFLAGS ?= -std=c11 -Wall -Wextra -Werror -O2
SANFLAGS ?= -std=c11 -Wall -Wextra -Werror -g -O1 -fsanitize=address,undefined
LDFLAGS := -lm -lpthread

LIB_SRCS := $(filter-out src/main.c,$(wildcard src/*.c))
HDRS := $(wildcard src/*.h)
TEST_SRCS := tests/test_physics.c

THREADS ?= 4

.PHONY: all test test-san screenshots gif clean

all: bhray

bhray: src/main.c $(LIB_SRCS) $(HDRS)
	$(CC) $(CFLAGS) -Isrc -o $@ src/main.c $(LIB_SRCS) $(LDFLAGS)

test_physics: $(TEST_SRCS) $(LIB_SRCS) $(HDRS)
	$(CC) $(CFLAGS) -Isrc -o $@ $(TEST_SRCS) $(LIB_SRCS) $(LDFLAGS)

test_physics_san: $(TEST_SRCS) $(LIB_SRCS) $(HDRS)
	$(CC) $(SANFLAGS) -Isrc -o $@ $(TEST_SRCS) $(LIB_SRCS) $(LDFLAGS)

test: test_physics
	./test_physics

test-san: test_physics_san
	./test_physics_san

screenshots: bhray
	mkdir -p screenshots
	./bhray -w 1280 -h 720 -s 4 -o screenshots/blackhole_main.ppm
	./bhray -w 1280 -h 720 -s 4 --tilt 70 --dist 22 -o screenshots/blackhole_angled.ppm
	sips -s format png screenshots/blackhole_main.ppm --out screenshots/blackhole_main.png
	sips -s format png screenshots/blackhole_angled.ppm --out screenshots/blackhole_angled.png
	rm -f screenshots/*.ppm

gif: bhray
	mkdir -p screenshots
	@set -e; \
	tmp=$$(mktemp -d /tmp/bhray_gif.XXXXXX); \
	cleanup() { rm -rf "$$tmp"; }; \
	trap cleanup EXIT; \
	trap 'cleanup; exit 130' INT; \
	trap 'cleanup; exit 143' TERM; \
	i=0; while [ $$i -lt 60 ]; do \
		args=$$(LC_ALL=C awk -v i=$$i 'BEGIN { pi = atan2(0, -1); printf "%.4f %.4f", 360.0 * i / 60.0, 80.0 + 5.0 * sin(2.0 * pi * i / 60.0) }'); \
		azim=$${args%% *}; tilt=$${args#* }; \
		frame=$$(printf "%s/frame_%03d.ppm" "$$tmp" $$i); \
		./bhray -w 720 -h 405 -s 3 --dist 36 --fov 46 --azim "$$azim" --tilt "$$tilt" --threads $(THREADS) -o "$$frame"; \
		i=$$((i + 1)); \
	done; \
	ffmpeg -y -loglevel error -framerate 20 -i "$$tmp/frame_%03d.ppm" \
		-vf "split[s0][s1];[s0]palettegen=stats_mode=diff[p];[s1][p]paletteuse=dither=bayer:bayer_scale=1" \
		-loop 0 screenshots/blackhole_orbit.gif
	@echo "Wrote screenshots/blackhole_orbit.gif"

clean:
	rm -f bhray test_physics test_physics_san *.o *.ppm
	rm -rf build *.dSYM
