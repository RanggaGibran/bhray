CC ?= cc
CFLAGS ?= -std=c11 -Wall -Wextra -Werror -O2
SANFLAGS ?= -std=c11 -Wall -Wextra -Werror -g -O1 -fsanitize=address,undefined
LDFLAGS := -lm -lpthread

LIB_SRCS := $(filter-out src/main.c,$(wildcard src/*.c))
HDRS := $(wildcard src/*.h)
TEST_SRCS := tests/test_physics.c

.PHONY: all test test-san screenshots clean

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

clean:
	rm -f bhray test_physics test_physics_san *.o *.ppm
	rm -rf build *.dSYM
