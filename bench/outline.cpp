/*
DELABELLA - Delaunay triangulation library
Copyright (C) 2018-2022 GUMIX - Marcin Sokalski
*/

// meshes the inside of an outline with Refine(), and with Triangle for comparison
//
//   clang++ -std=c++14 -O3 -ffp-contract=off -I. bench/outline.cpp delabella.cpp -o outline
//
// to have Triangle in it, put the same copy as for the demo program in triangle/
//
//   clang++ -std=c++14 -O3 -DTRILIBRARY -DANSI_DECLARATORS -DNO_TIMER "-DREAL=double" "-DVOID=void" -x c++ -c triangle/triangle.c
//   clang++ -std=c++14 -O3 -ffp-contract=off -DWITH_TRIANGLE -I. bench/outline.cpp delabella.cpp triangle.o -o outline
//
// usage: outline [size|angle] [number of points wanted in the mesh]
// without arguments it goes through both tests and all sizes

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <chrono>
#include <vector>

#include "delabella.h"

#ifdef WITH_TRIANGLE
#define REAL double
#define VOID void
#include "triangle/triangle.h"
#endif

typedef IDelaBella2<double, int> Delabella;

// smallest angle, in degrees
static const double min_angle = 20;

struct Point
{
	double x, y;
};

struct Outline
{
	std::vector<Point> points;
	std::vector<int> edges;
	Point hole;
	double max_area; // 0 = no limit
};

struct Result
{
	double before;	// time without refinement in microseconds
	double total;	// time of everything
	int points;		// number of points in the mesh
	int bad;		// number of triangles which do not meet the limits
};

static uint64_t Now()
{
	return (uint64_t)std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// smooth closed curve around the center, angle goes from 0 to 2 pi
static Point Wave(double angle, double radius, Point center)
{
	const double r = radius * (1 + 0.16 * std::sin(2 * angle + 0.5) + 0.12 * std::cos(3 * angle) + 0.07 * std::sin(5 * angle + 1) + 0.03 * std::cos(11 * angle + 2));
	const Point p = { center.x + r * std::cos(angle), center.y + r * std::sin(angle) };
	return p;
}

// adds the curve, divided into edges of about the same length
static void AddWave(Outline& outline, double radius, Point center, double length)
{
	const double two_pi = 6.283185307179586;
	const int steps = 20000;
	std::vector<double> way(steps + 1);
	Point last = Wave(0, radius, center);
	for (int i = 1; i <= steps; i++)
	{
		const Point p = Wave(two_pi * i / steps, radius, center);
		way[i] = way[i - 1] + std::sqrt((p.x - last.x) * (p.x - last.x) + (p.y - last.y) * (p.y - last.y));
		last = p;
	}

	const int first = (int)outline.points.size();
	const int num = std::max(16, (int)(way[steps] / length + 0.5));
	int at = 0;
	for (int i = 0; i < num; i++)
	{
		const double w = way[steps] * i / num;
		while (way[at + 1] <= w)
			at++;
		const double part = (w - way[at]) / (way[at + 1] - way[at]);
		outline.points.push_back(Wave(two_pi * (at + part) / steps, radius, center));
		outline.edges.push_back(first + i);
		outline.edges.push_back(first + (i + 1) % num);
	}
}

// outline with a hole in it, edges of the hole are 4 times shorter
static Outline MakeOutline(double length, bool limit_size)
{
	Outline outline;
	const Point center = { 0, 0 };
	outline.hole.x = 0.2;
	outline.hole.y = 0.1;
	AddWave(outline, 1, center, length);
	AddWave(outline, 0.2, outline.hole, length / 4);
	outline.max_area = 0;
	if (limit_size)
		outline.max_area = 0.5 * length * length;
	return outline;
}

static bool IsBad(const Point& a, const Point& b, const Point& c, double max_area)
{
	const Point p[3] = { a, b, c };
	const double area = std::abs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)) / 2;
	if (max_area > 0 && area > max_area)
		return true;
	for (int i = 0; i < 3; i++)
	{
		const Point& q = p[(i + 1) % 3];
		const Point& r = p[(i + 2) % 3];
		const double dot = (q.x - p[i].x) * (r.x - p[i].x) + (q.y - p[i].y) * (r.y - p[i].y);
		if (std::atan2(2 * area, dot) < min_angle * 0.017453292519943295)
			return true;
	}
	return false;
}

static Result RunDelabella(const Outline& outline)
{
	Result result = { 0, 0, 0, 0 };
	const int num = (int)outline.points.size();
	const int edges = (int)outline.edges.size() / 2;

	const uint64_t start = Now();
	Delabella* idb = Delabella::Create();
	idb->Triangulate(num, &outline.points[0].x, &outline.points[0].y, sizeof(Point));
	idb->ConstrainEdges(edges, &outline.edges[0], &outline.edges[1], 2 * sizeof(int));
	idb->FloodFill(false);
	result.before = (double)(Now() - start);
	const int added = idb->Refine(min_angle, outline.max_area);
	result.total = (double)(Now() - start);

	result.points = num + added;
	for (const Delabella::Simplex* f = idb->GetFirstDelaunaySimplex(); f; f = f->next)
	{
		if (!(f->flags & 0b01000000))
			continue;
		const Point a = { f->v[0]->x, f->v[0]->y };
		const Point b = { f->v[1]->x, f->v[1]->y };
		const Point c = { f->v[2]->x, f->v[2]->y };
		if (IsBad(a, b, c, outline.max_area))
			result.bad++;
	}
	idb->Destroy();
	return result;
}

#ifdef WITH_TRIANGLE
static double CallTriangle(const Outline& outline, const char* switches, Result& result)
{
	char options[64];
	std::snprintf(options, sizeof(options), "%s", switches);

	std::vector<Point> points = outline.points;
	std::vector<int> edges = outline.edges;
	Point hole = outline.hole;
	struct triangulateio in, out;
	std::memset(&in, 0, sizeof(in));
	std::memset(&out, 0, sizeof(out));
	in.pointlist = &points[0].x;
	in.numberofpoints = (int)points.size();
	in.segmentlist = &edges[0];
	in.numberofsegments = (int)edges.size() / 2;
	in.holelist = &hole.x;
	in.numberofholes = 1;

	uint64_t stages[8];
	const uint64_t start = Now();
	triangulate(options, &in, &out, 0, stages, Now);
	const double time = (double)(Now() - start);

	result.points = out.numberofpoints;
	result.bad = 0;
	const Point* p = (const Point*)out.pointlist;
	for (int i = 0; i < out.numberoftriangles; i++)
	{
		const int* t = out.trianglelist + 3 * i;
		if (IsBad(p[t[0]], p[t[1]], p[t[2]], outline.max_area))
			result.bad++;
	}

	std::free(out.pointlist);
	std::free(out.pointattributelist);
	std::free(out.pointmarkerlist);
	std::free(out.trianglelist);
	std::free(out.triangleattributelist);
	std::free(out.segmentlist);
	std::free(out.segmentmarkerlist);
	return time;
}

static Result RunTriangle(const Outline& outline)
{
	// edges of the outline are not split (YY), same as in delabella
	char switches[64];
	if (outline.max_area > 0)
		std::snprintf(switches, sizeof(switches), "QzpYYq%ga%.20f", min_angle, outline.max_area);
	else
		std::snprintf(switches, sizeof(switches), "QzpYYq%g", min_angle);

	Result result;
	result.before = CallTriangle(outline, "Qzp", result);
	result.total = CallTriangle(outline, switches, result);
	return result;
}
#endif

// repeats short runs, and keeps the median of times
static Result Repeat(Result (*run)(const Outline&), const Outline& outline)
{
	std::vector<double> before, total;
	Result result;
	const uint64_t start = Now();
	do
	{
		result = run(outline);
		before.push_back(result.before);
		total.push_back(result.total);
	} while (total.size() < 1000 && Now() - start < 1000000);
	std::sort(before.begin(), before.end());
	std::sort(total.begin(), total.end());
	result.before = before[before.size() / 2];
	result.total = total[total.size() / 2];
	return result;
}

static void Print(const char* name, const Result& r)
{
	std::printf("  %s %9d %7d %11.0f %11.0f\n", name, r.points, r.bad, r.before, r.total);
	std::fflush(stdout);
}

static void Test(const char* test, int wanted)
{
	const bool limit_size = std::strcmp(test, "size") == 0;

	// from a coarse mesh, number of points follows the length
	double length = 0.1;
	for (int i = 0; i < 4; i++)
	{
		const int points = RunDelabella(MakeOutline(length, limit_size)).points;
		if (limit_size)
			length *= std::sqrt((double)points / std::min(wanted, 20000));
		else
			length *= (double)points / std::min(wanted, 20000);
	}
	if (wanted > 20000 && limit_size)
		length *= std::sqrt(20000.0 / wanted);
	if (wanted > 20000 && !limit_size)
		length *= 20000.0 / wanted;

	const Outline outline = MakeOutline(length, limit_size);
	std::printf("%s N=%d, %d points on the outline\n", test, wanted, (int)outline.points.size());
	std::printf("         points     bad  before[us]   total[us]\n");
	Print("DLB", Repeat(RunDelabella, outline));
#ifdef WITH_TRIANGLE
	Print("TRI", Repeat(RunTriangle, outline));
#endif
}

int main(int argc, char* argv[])
{
	const int sizes[] = { 100, 250, 500, 1000, 2500, 5000, 10000, 25000, 50000, 100000, 250000, 500000, 1000000, 2500000, 5000000, 10000000 };
	const char* tests[] = { "size", "angle" };
	for (int i = 0; i < 2; i++)
	{
		if (argc > 1 && std::strcmp(argv[1], tests[i]))
			continue;
		if (argc > 2)
		{
			Test(tests[i], std::atoi(argv[2]));
			continue;
		}
		for (int j = 0; j < 16; j++)
			Test(tests[i], sizes[j]);
	}
	return 0;
}
