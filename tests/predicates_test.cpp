/*
DELABELLA - Delaunay triangulation library
Copyright (C) 2018-2022 GUMIX - Marcin Sokalski
*/

// compares signs of predicates with exact ones, on nearly degenerate points
// returns 0 if all of them are right

#include "../predicates.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

// rounding errors of products come from fma() or from splitting, whatever the machine is better at
// must not be linked with the library, which uses its own choice
#ifdef PREDICATES_TEST_FMA
static const bool fma_wanted = true;
#else
static const bool fma_wanted = false;
#endif

namespace predicates
{
	namespace detail
	{
		template <> struct use_fma<float> { static const bool value = fma_wanted; };
		template <> struct use_fma<double> { static const bool value = fma_wanted; };
	}
}

template <typename T>
static int Sign(T v)
{
	return (v > 0) - (v < 0);
}

// same numbers on all platforms
static uint64_t Bits()
{
	static uint64_t seed = 1;
	seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
	return seed >> 32;
}

static int64_t Random(int64_t max_abs)
{
	return (int64_t)(Bits() % (uint64_t)(2 * max_abs + 1)) - max_abs;
}

// <size> limits coordinates, their products do not fit in T but the result fits in 64 bits
template <typename T>
static int TestOrient(int64_t size, const char* type)
{
	int wrong = 0;
	for (int i = 0; i < 200000; i++)
	{
		// c is next to the line a-b
		const int64_t dx = Random(size / 64);
		const int64_t dy = dx + Random(3);
		const int64_t s = Random(31);
		const int64_t t = Random(31);
		const int64_t ax = Random(size / 2);
		const int64_t ay = Random(size / 2);
		const int64_t bx = ax + s * dx;
		const int64_t by = ay + s * dy;
		const int64_t cx = ax + t * dx + Random(1);
		const int64_t cy = ay + t * dy + Random(1);

		const int64_t exact = (ax - cx) * (by - cy) - (ay - cy) * (bx - cx);
		const T adaptive = predicates::adaptive::orient2d((T)ax, (T)ay, (T)bx, (T)by, (T)cx, (T)cy);
		if (Sign(adaptive) != Sign(exact))
			wrong++;
	}

	if (wrong)
		printf("[ERR] orient2d<%s>: %d wrong signs\n", type, wrong);
	return wrong;
}

template <typename T>
static int TestIncircle(int64_t size, const char* type)
{
	int wrong = 0;
	for (int i = 0; i < 200000; i++)
	{
		// corners of a square, d is moved a bit
		const int64_t ox = Random(size / 2);
		const int64_t oy = Random(size / 2);
		const int64_t p = Random(size / 2 - 1);
		const int64_t q = Random(size / 2 - 1);

		const int64_t ax = ox + p, ay = oy + q;
		const int64_t bx = ox - q, by = oy + p;
		const int64_t cx = ox - p, cy = oy - q;
		const int64_t dx = ox + q + Random(1), dy = oy - p + Random(1);

		const int64_t adx = ax - dx, ady = ay - dy;
		const int64_t bdx = bx - dx, bdy = by - dy;
		const int64_t cdx = cx - dx, cdy = cy - dy;
		const int64_t exact =
			(adx * adx + ady * ady) * (bdx * cdy - bdy * cdx) +
			(bdx * bdx + bdy * bdy) * (cdx * ady - cdy * adx) +
			(cdx * cdx + cdy * cdy) * (adx * bdy - ady * bdx);

		const T adaptive = predicates::adaptive::incircle((T)ax, (T)ay, (T)bx, (T)by, (T)cx, (T)cy, (T)dx, (T)dy);
		if (Sign(adaptive) != Sign(exact))
			wrong++;
	}

	if (wrong)
		printf("[ERR] incircle<%s>: %d wrong signs\n", type, wrong);
	return wrong;
}

// between 1 and 2 with all digits used
template <typename T>
static T RandomDigits()
{
	const uint64_t bits = (Bits() << 32) | Bits();
	return 1 + std::ldexp((T)(bits >> (64 - std::numeric_limits<T>::digits)), -std::numeric_limits<T>::digits);
}

template <typename T>
static T Move(T v, int way)
{
	if (way > 0)
		return std::nextafter(v, std::numeric_limits<T>::infinity());
	if (way < 0)
		return std::nextafter(v, T(0));
	return v;
}

// differences of coordinates are not exact, last stages of predicates are needed
template <typename T>
static int TestDigits(const char* type)
{
	int wrong_circle = 0;
	int wrong_line = 0;
	for (int i = 0; i < 100000; i++)
	{
		const T p = RandomDigits<T>();
		const T q = RandomDigits<T>();
		const int way = (int)(Bits() % 3) - 1;

		// corners of a square around origin, the last one is moved by one digit
		if (Sign(predicates::adaptive::incircle(p, q, -q, p, -p, -q, Move(q, way), -p)) != -way)
			wrong_circle++;

		// a line through origin and a point next to it
		if (Sign(predicates::adaptive::orient2d(p, q, -p, -q, p / 8, Move(q / 8, way))) != -way)
			wrong_line++;
	}

	if (wrong_circle || wrong_line)
		printf("[ERR] %s with all digits: %d wrong signs of incircle, %d of orient2d\n", type, wrong_circle, wrong_line);
	return wrong_circle + wrong_line;
}

int main()
{
	int wrong = 0;
	wrong += TestOrient<float>((int64_t)1 << 23, "float");
	wrong += TestOrient<double>((int64_t)1 << 29, "double");
	wrong += TestIncircle<float>((int64_t)1 << 13, "float");
	wrong += TestIncircle<double>((int64_t)1 << 14, "double");
	wrong += TestDigits<float>("float");
	wrong += TestDigits<double>("double");

	if (wrong)
		return 1;

	printf("all passed\n");
	return 0;
}
