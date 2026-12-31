/*
DELABELLA - Delaunay triangulation library
Copyright (C) 2018-2022 GUMIX - Marcin Sokalski
*/

// returns 0 if all tests have passed, otherwise says what went wrong

#include "../delabella.h" // goes first, must not depend on other headers

#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <vector>

static int errors = 0;

static void Check(bool ok, const char* test, const char* what)
{
	if (!ok)
	{
		printf("[ERR] %s: %s\n", test, what);
		errors++;
	}
}

// input of a test, points and constraint edges
template <typename T, typename I>
struct Input
{
	std::vector<T> xy;
	std::vector<I> ab;

	void Point(double x, double y)
	{
		xy.push_back((T)x);
		xy.push_back((T)y);
	}

	void Edge(int a, int b)
	{
		ab.push_back((I)a);
		ab.push_back((I)b);
	}

	I NumPoints() const
	{
		return (I)(xy.size() / 2);
	}

	I NumEdges() const
	{
		return (I)(ab.size() / 2);
	}

	// closed outline of a rectangle, every side is divided into <div> edges
	void Rect(double x0, double y0, double x1, double y1, int div)
	{
		const double x[4] = {x0, x1, x1, x0};
		const double y[4] = {y0, y0, y1, y1};
		const int first = (int)NumPoints();
		const int num = 4 * div;

		for (int i = 0; i < num; i++)
		{
			const int s = i / div;
			const int e = (s + 1) % 4;
			const double t = (double)(i % div) / div;
			Point(x[s] + t * (x[e] - x[s]), y[s] + t * (y[e] - y[s]));
			Edge(first + i, first + (i + 1) % num);
		}
	}

	// random multiples of 1/<div> between 0 and 1, same on all platforms
	void Random(int num, uint64_t seed, int div = 10007)
	{
		for (int i = 0; i < num; i++)
		{
			double xy[2];
			for (int j = 0; j < 2; j++)
			{
				seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
				xy[j] = (double)((seed >> 33) % (uint64_t)div) / div;
			}
			Point(xy[0], xy[1]);
		}
	}

	I Triangulate(IDelaBella2<T, I>* idb) const
	{
		return idb->Triangulate(NumPoints(), &xy[0], &xy[1], 2 * sizeof(T));
	}

	I Constrain(IDelaBella2<T, I>* idb) const
	{
		return idb->ConstrainEdges(NumEdges(), &ab[0], &ab[1], 2 * sizeof(I));
	}
};

template <typename V>
static double Dist(const V* a, const V* b)
{
	const double dx = (double)b->x - (double)a->x;
	const double dy = (double)b->y - (double)a->y;
	return std::sqrt(dx * dx + dy * dy);
}

// positive for clockwise order
template <typename V>
static double Area(const V* a, const V* b, const V* c)
{
	const double abx = (double)b->x - (double)a->x;
	const double aby = (double)b->y - (double)a->y;
	const double acx = (double)c->x - (double)a->x;
	const double acy = (double)c->y - (double)a->y;
	return (aby * acx - abx * acy) / 2;
}

template <typename F>
static double Area(const F* f)
{
	return Area(f->v[0], f->v[1], f->v[2]);
}

// angle at c in degrees
template <typename V>
static double Angle(const V* a, const V* b, const V* c)
{
	const double ax = (double)a->x - (double)c->x;
	const double ay = (double)a->y - (double)c->y;
	const double bx = (double)b->x - (double)c->x;
	const double by = (double)b->y - (double)c->y;
	return std::atan2(std::fabs(ax * by - ay * bx), ax * bx + ay * by) * 180 / 3.14159265358979323846;
}

template <typename F>
static double SmallestAngle(const F* f)
{
	double smallest = 180;
	for (int i = 0; i < 3; i++)
	{
		const double a = Angle(f->v[(i + 1) % 3], f->v[(i + 2) % 3], f->v[i]);
		if (a < smallest)
			smallest = a;
	}
	return smallest;
}

template <typename T, typename I>
static double InteriorArea(const IDelaBella2<T, I>* idb)
{
	double area = 0;
	const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
	for (; f; f = f->next)
	{
		if (f->IsInterior(0))
			area += Area(f);
	}
	return area;
}

template <typename T, typename I>
static I NumFixedEdges(const IDelaBella2<T, I>* idb)
{
	I twice = 0;
	const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
	for (; f; f = f->next)
	{
		for (int i = 0; i < 3; i++)
		{
			if (f->IsEdgeFixed(i))
			{
				twice++;
				if (!f->f[i]->IsDelaunay())
					twice++;
			}
		}
	}
	return twice / 2;
}

// checks that lists are complete, neighbors match and all edges are constrained Delaunay
template <typename T, typename I>
static void CheckMesh(const IDelaBella2<T, I>* idb, const char* test)
{
	typedef typename IDelaBella2<T, I>::Simplex Simplex;
	typedef typename IDelaBella2<T, I>::Vertex Vertex;

	idb->CheckTopology();

	I faces = 0;
	bool neighbors = true;
	bool oriented = true;
	bool delaunay = true;
	bool fixed = true;

	for (const Simplex* f = idb->GetFirstDelaunaySimplex(); f; f = f->next)
	{
		faces++;
		// a flat triangle may seem inverted by rounding of its area
		if (Area(f) < -1e-15)
			oriented = false;

		for (int i = 0; i < 3; i++)
		{
			const Vertex* a = f->v[(i + 1) % 3];
			const Vertex* b = f->v[(i + 2) % 3];
			const Simplex* n = f->f[i];

			int back = 0;
			while (back < 3 && (n->f[back] != f || n->v[(back + 1) % 3] != b || n->v[(back + 2) % 3] != a))
				back++;

			if (back == 3)
			{
				neighbors = false;
				continue;
			}

			if (!n->IsDelaunay())
				continue;

			if (f->IsEdgeFixed(i) != n->IsEdgeFixed(back))
				fixed = false;

			// opposite angles add up to 180 on a common circle
			if (!f->IsEdgeFixed(i) && Angle(a, b, f->v[i]) + Angle(a, b, n->v[back]) > 180.01)
				delaunay = false;
		}
	}

	I boundary = 0;
	const Vertex* v = idb->GetFirstBoundaryVertex();
	do
	{
		boundary++;
		v = v->next;
	} while (v != idb->GetFirstBoundaryVertex());

	I internal = 0;
	for (v = idb->GetFirstInternalVertex(); v; v = v->next)
		internal++;

	Check(neighbors, test, "neighbors do not match");
	Check(oriented, test, "inverted triangle");
	Check(fixed, test, "constraint is set on one side only");
	Check(delaunay, test, "not constrained Delaunay");
	Check(faces == idb->GetNumPolygons(), test, "wrong number of triangles");
	Check(faces * 3 == idb->GetNumOutputIndices(), test, "wrong number of indices");
	Check(faces == 2 * (boundary + internal) - 2 - boundary, test, "triangles do not add up to vertices");
	Check(boundary == idb->GetNumBoundaryVerts(), test, "wrong number of boundary vertices");
	Check(internal == idb->GetNumInternalVerts(), test, "wrong number of internal vertices");
}

static bool Near(double a, double b, double tolerance)
{
	return std::fabs(a - b) <= tolerance;
}

template <typename T, typename I>
static void TestTriangulate()
{
	const char* test = "Triangulate";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	Input<T, I> in;
	in.Random(500, 1);
	Check(in.Triangulate(idb) > 0, test, "failed");
	CheckMesh(idb, test);

	Input<T, I> line;
	for (int i = 0; i < 10; i++)
		line.Point(i, 2 * i);
	Check(line.Triangulate(idb) < 0, test, "colinear points not detected");
	const typename IDelaBella2<T, I>::Vertex* v = idb->GetFirstBoundaryVertex();
	int num = 0;
	for (; v; v = v->next, num++)
		Check(!v->next || std::abs(v->next->i - v->i) == 1, test, "colinear points are not in order");
	Check(num == 10, test, "colinear point is missing");
	line.Edge(0, 9);
	Check(line.Constrain(idb) == 0, test, "constraint without triangles");
	Check(idb->Polygonize() == 0, test, "polygons without triangles");

	idb->Destroy();
}


// points on a smooth curve with nothing inside, order of input must not matter
template <typename T, typename I>
static void TestOutline()
{
	const char* test = "Triangulate outline";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	const int nums[] = {50, 1100, 20000};
	for (int i = 0; i < 3; i++)
	{
		const int num = nums[i];
		if (num > std::numeric_limits<I>::max() / 7)
			continue;
		I faces = 0;
		for (int order = 0; order < 3; order++)
		{
			Input<T, I> in;
			for (int j = 0; j < num; j++)
			{
				// along the curve, backwards, scattered
				int k = j;
				if (order == 1)
					k = num - 1 - j;
				if (order == 2)
					k = (int)((long long)j * 7919 % num);
				const double a = 6.283185307179586 * k / num;
				const double r = 1 + 0.2 * std::sin(2 * a + 0.5) + 0.1 * std::cos(3 * a) + 0.05 * std::sin(5 * a + 1);
				in.Point(r * std::cos(a), r * std::sin(a));
			}
			// some of them again
			for (int j = 0; j < num; j += 9)
				in.Point(in.xy[2 * j], in.xy[2 * j + 1]);

			const I indices = in.Triangulate(idb);
			CheckMesh(idb, test);
			Check(indices > 0 && (order == 0 || indices == faces), test, "result depends on order of points");
			faces = indices;

			bool found = true;
			for (I j = 0; j < in.NumPoints(); j++)
			{
				const typename IDelaBella2<T, I>::Vertex* v = idb->GetVertexByIndex(j);
				if (!v || v->x != in.xy[2 * j] || v->y != in.xy[2 * j + 1])
					found = false;
			}
			Check(found, test, "wrong vertex for an index");

			// only a part of vertices is inserted, same ones count too
			const I part = (I)(num / 2 + 3);
			const I stopped = idb->Triangulate(in.NumPoints(), &in.xy[0], &in.xy[1], 2 * sizeof(T), part);
			Check(stopped > 0 && idb->GetNumBoundaryVerts() + idb->GetNumInternalVerts() <= part, test, "wrong number of vertices after a stop");
		}
	}

	idb->Destroy();
}

template <typename T, typename I>
static void TestConstrain()
{
	const char* test = "ConstrainEdges";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	// square with a hole
	Input<T, I> in;
	in.Rect(0, 0, 4, 4, 1);
	in.Rect(1, 1, 3, 2, 1);
	in.Triangulate(idb);
	in.Constrain(idb);
	CheckMesh(idb, test);
	Check(NumFixedEdges(idb) == 8, test, "constraint is missing");

	idb->FloodFill(false);
	Check(Near(InteriorArea(idb), 14, 1e-5), test, "wrong interior");

	idb->Destroy();
}

template <typename T, typename I>
static void TestCircle()
{
	const char* test = "circle";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	for (int num = 90; num < 110; num++)
	{
		Input<T, I> in;
		for (int i = 0; i < num; i++)
		{
			const double angle = i * 3.14159265358979323846 / 180;
			in.Point(5 * std::cos(angle), 5 * std::sin(angle));
			in.Edge(i, (i + 1) % num);
		}
		Check(in.Triangulate(idb) > 0, test, "failed");
		in.Constrain(idb);
		CheckMesh(idb, test);
		Check(NumFixedEdges(idb) == num, test, "constraint is missing");
	}

	idb->Destroy();
}

template <typename T, typename I>
static void TestVoronoi()
{
	const char* test = "Voronoi";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	Input<T, I> in;
	in.Random(100, 4);
	in.Triangulate(idb);

	const I num = idb->GenVoronoiDiagramPolys(0);
	std::vector<I> polys(num);
	I closed = 0;
	Check(idb->GenVoronoiDiagramPolys(&polys[0], 0, &closed) == num, test, "wrong number of indices");

	const I verts = idb->GenVoronoiDiagramVerts(0, 0);
	I ends = 0;
	for (I i = 0; i < num; i++)
	{
		if (polys[i] == (I)~0)
			ends++;
		else
			Check(polys[i] >= 0 && polys[i] < verts, test, "index out of range");
	}
	Check(ends == idb->GetNumBoundaryVerts() + idb->GetNumInternalVerts(), test, "wrong number of polygons");
	Check(closed > 0 && closed < num && polys[closed - 1] == (I)~0, test, "wrong number of closed indices");

	// faces of a square grid become squares
	Input<T, I> grid;
	for (int i = 0; i < 36; i++)
		grid.Point(i % 6, i / 6);
	grid.Triangulate(idb);
	Check(idb->Polygonize() == 25, test, "25 squares expected");
	const I few = idb->GenVoronoiDiagramPolys(0);
	polys.assign(2 * few, -7);
	Check(idb->GenVoronoiDiagramPolys(&polys[0], 0, &closed) == few, test, "wrong number of indices of squares");
	Check(polys[few - 1] == (I)~0 && polys[few] == -7, test, "number of indices does not match");
	Check(closed == 16 * 5 && polys[closed - 1] == (I)~0, test, "closed cells should have 4 corners");

	idb->Destroy();
}

template <typename T, typename I>
static void TestPolygonize()
{
	const char* test = "Polygonize";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	// few places, so many points are on common circles
	for (int i = 0; i < 300; i++)
	{
		Input<T, I> in;
		in.Random(20, i, 5);
		for (size_t j = 0; j < in.xy.size(); j++)
			in.xy[j] = std::floor(5 * in.xy[j] + (T)0.5);
		const I faces = in.Triangulate(idb) / 3;
		if (faces <= 0)
			continue;

		const I polys = idb->Polygonize();
		Check(polys > 0 && polys <= faces && idb->GetNumPolygons() == polys, test, "wrong number of polygons");

		I num = 0;
		const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
		for (; f && num <= faces; f = f->next, num++)
		{
			Check(f->IsDelaunay(), test, "hull face is listed");
			Check(f->index >= 0 && f->index < polys, test, "wrong index");
		}
		Check(num == faces, test, "wrong number of triangles");

		// v[0], v[1], v[2] of the first face and v[0] of others go around the polygon
		f = idb->GetFirstDelaunaySimplex();
		while (f)
		{
			std::vector<const typename IDelaBella2<T, I>::Vertex*> v;
			for (int j = 0; j < 3; j++)
				v.push_back(f->v[j]);
			const I poly = f->index;
			for (f = f->next; f && f->index == poly; f = f->next)
				v.push_back(f->v[0]);

			bool convex = true;
			for (size_t j = 0; j < v.size(); j++)
			{
				if (Area(v[j], v[(j + 1) % v.size()], v[(j + 2) % v.size()]) <= 0)
					convex = false;
			}
			Check(convex, test, "vertices of a polygon are in a wrong order");
		}
	}

	idb->Destroy();
}

template <typename T, typename I>
static void TestAddedPoints()
{
	const char* test = "GetNumAddedPoints";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	Input<T, I> in;
	in.Random(100, 2);
	in.Triangulate(idb);
	Check(idb->GetNumAddedPoints() == 0, test, "not 0 after Triangulate");
	Check(idb->GetVertexByIndex(99) != 0, test, "last point is missing");
	Check(idb->GetVertexByIndex(100) == 0, test, "index out of range is accepted");

	idb->Destroy();
}

template <typename T, typename I>
static double ShortestEdge(const IDelaBella2<T, I>* idb)
{
	double shortest = 1e30;
	const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
	for (; f; f = f->next)
	{
		for (int i = 0; i < 3; i++)
		{
			const double len = Dist(f->v[(i + 1) % 3], f->v[(i + 2) % 3]);
			if (len < shortest)
				shortest = len;
		}
	}
	return shortest;
}

// fixed edges must not go anywhere else than edges of the input
template <typename T, typename I>
static void CheckEdges(const IDelaBella2<T, I>* idb, const Input<T, I>& in, const char* test)
{
	typedef typename IDelaBella2<T, I>::Vertex Vertex;
	const double limit = 200 * (double)std::numeric_limits<T>::epsilon() + 1e-13;

	double worst = 0;
	const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
	for (; f; f = f->next)
	{
		for (int i = 0; i < 3; i++)
		{
			if (!f->IsEdgeFixed(i))
				continue;

			// furthest end of the fixed edge from the best of input edges
			const Vertex* end[2] = {f->v[(i + 1) % 3], f->v[(i + 2) % 3]};
			double best = 1e30;
			for (size_t j = 0; j < in.ab.size(); j += 2)
			{
				const Vertex* a = idb->GetVertexByIndex(in.ab[j]);
				const Vertex* b = idb->GetVertexByIndex(in.ab[j + 1]);
				const double len = Dist(a, b);
				if (len == 0)
					continue;

				double far = 0;
				for (int k = 0; k < 2; k++)
				{
					// distance from the line, or from its end when beyond it
					double d = std::fabs(2 * Area(a, b, end[k])) / len;
					if (Dist(a, end[k]) > len + limit)
						d = Dist(b, end[k]);
					if (Dist(b, end[k]) > len + limit)
						d = Dist(a, end[k]);
					if (d > far)
						far = d;
				}
				if (far < best)
					best = far;
			}
			if (best > worst)
				worst = best;
		}
	}
	Check(worst < limit, test, "edge has moved");
}

template <typename T, typename I>
static void TestSplit()
{
	const char* test = "ConstrainAndSplitEdges";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();
	I unresolved = -1;

	// diagonals of a square
	Input<T, I> cross;
	cross.Rect(0, 0, 2, 2, 1);
	cross.Edge(0, 2);
	cross.Edge(1, 3);
	cross.Triangulate(idb);
	I num = idb->ConstrainAndSplitEdges(cross.NumEdges(), &cross.ab[0], &cross.ab[1], 0, &unresolved);
	CheckMesh(idb, test);
	Check(num == 1 && idb->GetNumAddedPoints() == 1 && unresolved == 0, test, "one crossing expected");
	Check(NumFixedEdges(idb) == 8, test, "constraint is missing");
	const typename IDelaBella2<T, I>::Vertex* v = idb->GetVertexByIndex(4);
	Check(v && v->i == 4 && Near(v->x, 1, 1e-5) && Near(v->y, 1, 1e-5), test, "crossing is misplaced");

	// no point is allowed
	cross.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(cross.NumEdges(), &cross.ab[0], &cross.ab[1], 0, &unresolved, 0);
	CheckMesh(idb, test);
	Check(num == 0 && unresolved == 1, test, "crossing should be left");

	// same as ConstrainEdges() if nothing crosses
	Input<T, I> hole;
	hole.Rect(0, 0, 4, 4, 1);
	hole.Rect(1, 1, 3, 2, 1);
	hole.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(hole.NumEdges(), &hole.ab[0], &hole.ab[1], 0, &unresolved);
	CheckMesh(idb, test);
	Check(num == 0 && unresolved == 0 && NumFixedEdges(idb) == 8, test, "nothing to split expected");

	// slanted grid of lines, every pair crosses
	const int lines = 9;
	Input<T, I> grid;
	for (int i = 0; i < lines; i++)
	{
		grid.Point(i, -1);
		grid.Point(i + 0.37, lines);
		grid.Edge(4 * i, 4 * i + 1);
		grid.Point(-1, i);
		grid.Point(lines, i + 0.21);
		grid.Edge(4 * i + 2, 4 * i + 3);
	}
	grid.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(grid.NumEdges(), &grid.ab[0], &grid.ab[1], 0, &unresolved);
	CheckMesh(idb, test);
	Check(num == lines * lines && unresolved == 0, test, "every pair should cross once");
	Check(NumFixedEdges(idb) == 2 * lines * (lines + 1), test, "constraint is missing");

	// outlines which overlap, only one of them covers odd areas
	Input<T, I> squares;
	squares.Rect(0, 0, 2, 2, 1);
	squares.Rect(1, 1, 3, 3, 1);
	squares.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(squares.NumEdges(), &squares.ab[0], &squares.ab[1], 0, &unresolved);
	idb->FloodFill(false);
	CheckMesh(idb, test);
	Check(num == 2 && Near(InteriorArea(idb), 6, 1e-5), test, "wrong interior");

	// an edge passing through a vertex, and crossing another one behind it
	Input<T, I> through;
	through.Point(0, 0);
	through.Point(1, 0);
	through.Point(3, 0);
	through.Point(2, 1);
	through.Point(2, -1);
	through.Edge(3, 4);
	through.Edge(0, 2);
	through.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(through.NumEdges(), &through.ab[0], &through.ab[1], 0, &unresolved);
	CheckMesh(idb, test);
	Check(num == 1 && unresolved == 0 && NumFixedEdges(idb) == 5, test, "constraint is missing");

	// ends of the second edge are next to the first one, and it must not be moved away
	Input<T, I> touch;
	touch.Point(0.5, 0.1);
	touch.Point(0.2, 0);
	touch.Point(1, 0.6);
	touch.Point(0.4, 0.6);
	touch.Point(0.5, 0.5);
	touch.Point(0.8, 0.45);
	touch.Edge(2, 1);
	touch.Edge(1, 5);
	touch.Edge(0, 3);
	touch.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(touch.NumEdges(), &touch.ab[0], &touch.ab[1], 0, &unresolved);
	CheckMesh(idb, test);
	CheckEdges(idb, touch, test);
	Check(unresolved == 0, test, "crossing was not split");

	// edges given twice, or once more later, cross at the same point
	Input<T, I> twice;
	twice.Rect(0, 0, 1, 1, 1);
	twice.Point(0.1, 0.37);
	twice.Point(0.9, 0.61);
	twice.Point(0.3, 0.9);
	twice.Point(0.23, 0.1);
	twice.Edge(4, 5);
	twice.Edge(6, 7);
	twice.Edge(4, 5);
	twice.Edge(7, 6);
	twice.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(twice.NumEdges(), &twice.ab[0], &twice.ab[1], 0, &unresolved);
	Check(num == 1 && unresolved == 0, test, "one point expected");
	num = idb->ConstrainAndSplitEdges(twice.NumEdges(), &twice.ab[0], &twice.ab[1], 0, &unresolved, 0);
	CheckMesh(idb, test);
	Check(num == 0 && unresolved == 0 && NumFixedEdges(idb) == 8, test, "no more points expected");

	// corner of a small triangle is on a side of a large one, but for rounding
	for (int i = 1; i < 60; i++)
	{
		const double x = 0.1 + 0.8 * i / 60;
		const double y = 0.37 + 0.3 * (x - 0.1);
		Input<T, I> corner;
		corner.Point(0.1, 0.37);
		corner.Point(0.9, 0.61);
		corner.Point(0.4, 0.95);
		corner.Point(x, y);
		corner.Point(x - 0.05, y - 0.2);
		corner.Point(x + 0.05, y - 0.2);
		for (int j = 0; j < 6; j++)
			corner.Edge(j, j / 3 * 3 + (j + 1) % 3);
		corner.Triangulate(idb);
		num = idb->ConstrainAndSplitEdges(corner.NumEdges(), &corner.ab[0], &corner.ab[1], 0, &unresolved);
		idb->FloodFill(false);
		CheckMesh(idb, test);
		CheckEdges(idb, corner, test);
		Check(num == 0 && unresolved == 0, test, "corner should be used");
		Check(Near(InteriorArea(idb), 0.196 + 0.01, 1e-5), test, "wrong interior at a corner");
	}

	// crossing rounds to the end of an edge, so the other one is led through that vertex
	Input<T, I> close;
	close.Point(1, 1);
	close.Point(2, 2);
	close.Point(0, 1);
	close.Point(8, 1 + (double)std::numeric_limits<T>::epsilon());
	close.Edge(0, 1);
	close.Edge(2, 3);
	close.Triangulate(idb);
	num = idb->ConstrainAndSplitEdges(close.NumEdges(), &close.ab[0], &close.ab[1], 0, &unresolved);
	CheckMesh(idb, test);
	Check(num == 0 && unresolved == 0 && NumFixedEdges(idb) == 3, test, "edge is not led through the vertex");

	idb->Destroy();
}

template <typename T, typename I>
static void TestSplitTouch()
{
	const char* test = "ConstrainAndSplitEdges touching";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();
	I unresolved = -1;

	// an edge ends on another one, but for rounding, on either side of it
	for (int i = -3; i <= 3; i++)
	{
		for (int order = 0; order < 2; order++)
		{
			Input<T, I> in;
			in.Point(0, 0);
			in.Point(3, 1);
			in.Point(1.5, 0.5 + i * std::numeric_limits<T>::epsilon());
			in.Point(2, 3);
			in.Point(1, -2);
			if (order)
			{
				in.Edge(2, 3);
				in.Edge(0, 1);
			}
			else
			{
				in.Edge(0, 1);
				in.Edge(2, 3);
			}
			in.Triangulate(idb);
			const I num = idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved);
			CheckMesh(idb, test);
			CheckEdges(idb, in, test);
			Check(num == 0 && unresolved == 0 && NumFixedEdges(idb) == 3, test, "edges should be joined");
		}
	}

	// many of them next to each other end on the same edge, it is led through all
	const int num = 1000;
	Input<T, I> comb;
	comb.Point(0, 0);
	comb.Point(3, 1);
	for (int i = 1; i <= num; i++)
	{
		comb.Point(3.0 * i / (num + 1), 1.0 * i / (num + 1));
		comb.Point(3.0 * i / (num + 1), 2);
		comb.Edge(2 * i, 2 * i + 1);
	}
	comb.Edge(0, 1);
	comb.Triangulate(idb);
	Check(idb->ConstrainAndSplitEdges(comb.NumEdges(), &comb.ab[0], &comb.ab[1], 0, &unresolved) == 0, test, "nothing to split expected");
	CheckMesh(idb, test);
	Check(unresolved == 0 && NumFixedEdges(idb) == 2 * num + 1, test, "edge is not led through all vertices");

	// star shaped outlines with points moved onto edges
	for (int i = 0; i < 300; i++)
	{
		Input<T, I> in;
		in.Random(20, 600 + i);
		for (int j = 0; j < 20; j++)
			in.Edge(j, (j + 1) % 20);
		for (int j = 0; j < 20; j++)
		{
			const int k = (j + 1) % 20;
			const double t = (j + 1) / 22.0;
			in.Point(in.xy[2 * j] + t * (in.xy[2 * k] - in.xy[2 * j]), in.xy[2 * j + 1] + t * (in.xy[2 * k + 1] - in.xy[2 * j + 1]));
			in.Edge(20 + j, (j + 7) % 20);
		}
		in.Triangulate(idb);
		idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved);
		CheckMesh(idb, test);
		CheckEdges(idb, in, test);
		Check(unresolved == 0, test, "constraint was broken");
	}

	idb->Destroy();
}

// edges given more than once, crossings which are hard to place
template <typename T, typename I>
static void TestSplitHard()
{
	const char* test = "ConstrainAndSplitEdges hard";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();
	const double eps = (double)std::numeric_limits<T>::epsilon();
	I unresolved = -1;

	// one of two triangles is given twice, so it has no inside, corner of the other one is on its edge
	for (int i = 0; i < 28; i++)
	{
		const int twice = i % 2;
		const int first = i / 2 % 2;
		Input<T, I> in;
		in.Point(0, 0);
		in.Point(3, 1);
		in.Point(0, 4);
		in.Point(1.5, 0.5 + (i / 4 - 3) * eps);
		in.Point(2, 3);
		in.Point(1, 5);
		for (int j = 0; j < 2; j++)
		{
			const int tri = (first + j) % 2;
			int times = 1;
			if (tri == twice)
				times = 2;
			for (int k = 0; k < 3 * times; k++)
				in.Edge(3 * tri + k % 3, 3 * tri + (k + 1) % 3);
		}
		in.Triangulate(idb);
		idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved);
		idb->FloodFill(false);
		CheckMesh(idb, test);
		CheckEdges(idb, in, test);

		double area = 6;
		if (!twice)
			area = 1.75;
		Check(unresolved == 0 && Near(InteriorArea(idb), area, 100 * eps), test, "wrong inside of edges given twice");
	}

	// many crossings, all edges are given twice in one call
	if (std::numeric_limits<I>::max() / 7 > 10000)
	{
		Input<T, I> in;
		in.Random(250, 5);
		for (int i = 0; i < 500; i++)
			in.Edge(i % 250, (i % 250 * 7 + 101) % 250);
		in.Triangulate(idb);
		idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved);
		CheckMesh(idb, test);
		Check(unresolved == 0, test, "constraint was broken, edges given twice");
	}

	// a short edge crosses a long one at a tiny angle, the new point has to be on both
	Input<T, I> cross;
	cross.Point(-1.3360874344061888, -0.43010571942312875);
	cross.Point(1.3360874344061888, 0.43010571942314585);
	cross.Point(-0.00045853294101791761, -0.00014760833416413132);
	cross.Point(0.00092399203853973943, 0.00029744629750480945);
	cross.Edge(0, 1);
	cross.Edge(2, 3);
	cross.Triangulate(idb);
	if (idb->ConstrainAndSplitEdges(2, &cross.ab[0], &cross.ab[1], 0, &unresolved) > 0)
	{
		const typename IDelaBella2<T, I>::Vertex* v = idb->GetVertexByIndex(4);
		Check(v->x > cross.xy[4] && v->x < cross.xy[6], test, "point is not on the short edge");
	}
	CheckMesh(idb, test);
	Check(unresolved == 0, test, "constraint was broken, tiny angle");

	// many edges through the same place, with vertices a few digits from it
	int broken = 0;
	for (int i = 0; i < 300; i++)
	{
		Input<T, I> in;
		in.Random(14, 1200 + i);
		Input<T, I> star;
		for (int j = 0; j < 10; j++)
		{
			const double x = in.xy[2 * j] - 0.5;
			const double y = in.xy[2 * j + 1] - 0.5;
			star.Point(0.7 + x, 0.4 + y);
			star.Point(0.7 - x, 0.4 - y);
			star.Edge(2 * j, 2 * j + 1);
		}
		for (int j = 10; j < 14; j++)
			star.Point(0.7 + 60 * eps * (in.xy[2 * j] - 0.5), 0.4 + 60 * eps * (in.xy[2 * j + 1] - 0.5));
		star.Triangulate(idb);
		idb->ConstrainAndSplitEdges(star.NumEdges(), &star.ab[0], &star.ab[1], 0, &unresolved);
		CheckMesh(idb, test);
		CheckEdges(idb, star, test);
		broken += (int)unresolved;
	}
	Check(broken < 10, test, "constraint was broken, same place"); // there is not always room for all

	idb->Destroy();
}

template <typename T, typename I>
static void TestSplitReuse()
{
	const char* test = "ConstrainAndSplitEdges again";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();
	I unresolved = -1;

	// smaller input with duplicates after a larger one
	Input<T, I> large;
	large.Random(100, 5);
	large.Triangulate(idb);
	Input<T, I> small;
	for (int i = 0; i < 25; i++)
		small.Rect(0, 0, 1, 1, 1);
	small.ab.clear();
	small.Edge(0, 2);
	small.Edge(1, 3);
	small.Triangulate(idb);
	const I num = idb->ConstrainAndSplitEdges(2, &small.ab[0], &small.ab[1], 0, &unresolved);
	CheckMesh(idb, test);
	Check(num == 1 && idb->GetVertexByIndex(100) && idb->GetVertexByIndex(100)->i == 100, test, "wrong index of added point");

	idb->Destroy();
}

template <typename T, typename I>
static void TestSplitRandom()
{
	const char* test = "ConstrainAndSplitEdges random";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	// edges of a star shaped outline cross at many angles, some next to vertices
	for (int i = 0; i < 100; i++)
	{
		const int num = 30;
		Input<T, I> in;
		in.Random(num, 100 + i);
		for (int j = 0; j < num; j++)
			in.Edge(j, (j + 1) % num);

		in.Triangulate(idb);
		I unresolved = -1;
		Check(idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved) > 0, test, "no crossing found");
		CheckMesh(idb, test);
		CheckEdges(idb, in, test);
		Check(unresolved == 0, test, "crossing was not split");

		// still constrained Delaunay if some have to be broken
		in.Triangulate(idb);
		Check(idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved, 5) <= 5, test, "too many points");
		CheckMesh(idb, test);
	}

	// many edges cross at the same place or overlap, up to rounding
	for (int i = 0; i < 300; i++)
	{
		const int num = 30;
		Input<T, I> in;
		in.Random(num, 200 + i, 7);
		for (int j = 0; j < num; j++)
			in.Edge(j, (j + 1) % num);

		in.Triangulate(idb);
		I unresolved = -1;
		Check(idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved) >= 0, test, "failed");
		CheckMesh(idb, test);
		CheckEdges(idb, in, test);
		Check(unresolved == 0, test, "crossing was not split");
		Check(ShortestEdge(idb) > 32 * (double)std::numeric_limits<T>::epsilon(), test, "crossings are not merged");

		// still constrained Delaunay if some have to be broken
		in.Triangulate(idb);
		Check(idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0, &unresolved, 5) <= 5, test, "too many points");
		CheckMesh(idb, test);
	}

	idb->Destroy();
}

template <typename T, typename I>
static double WorstAngle(const IDelaBella2<T, I>* idb)
{
	double worst = 180;
	const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
	for (; f; f = f->next)
	{
		if (f->IsInterior(0) && SmallestAngle(f) < worst)
			worst = SmallestAngle(f);
	}
	return worst;
}

template <typename T, typename I>
static void TestRefineAngle()
{
	const char* test = "Refine angle";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	// long strip has only thin triangles at first
	Input<T, I> in;
	for (int i = 0; i < 80; i++)
	{
		if (i < 32)
			in.Point(i / 8.0, 0);
		else if (i < 40)
			in.Point(4, (i - 32) / 8.0);
		else if (i < 72)
			in.Point((72 - i) / 8.0, 1);
		else
			in.Point(0, (80 - i) / 8.0);
		in.Edge(i, (i + 1) % 80);
	}
	in.Triangulate(idb);
	in.Constrain(idb);
	Check(WorstAngle(idb) < 10, test, "input is too good");

	const I faces = idb->GetNumPolygons();
	const I num = idb->Refine(20);
	CheckMesh(idb, test);
	Check(num > 0 && num == idb->GetNumAddedPoints(), test, "wrong number of points");
	Check(idb->GetNumPolygons() == faces + 2 * num, test, "wrong number of triangles");
	Check(WorstAngle(idb) > 19.99, test, "angle is not met");
	Check(Near(InteriorArea(idb), 4, 1e-5), test, "area has changed");
	Check(NumFixedEdges(idb) == in.NumEdges(), test, "constraint was split");
	Check(idb->GetNumBoundaryVerts() == in.NumPoints(), test, "boundary was split");

	const I last = in.NumPoints() + num - 1;
	Check(idb->GetNumInputPoints() == in.NumPoints(), test, "input points have changed");
	Check(idb->GetVertexByIndex(last) && idb->GetVertexByIndex(last)->i == last, test, "wrong index of last vertex");
	Check(!idb->GetVertexByIndex(last + 1), test, "index out of range is accepted");

	// not constrained at all
	Input<T, I> cloud;
	cloud.Random(200, 3);
	cloud.Triangulate(idb);
	Check(idb->GetNumAddedPoints() == 0, test, "not 0 after Triangulate");
	const double area = InteriorArea(idb);
	const I boundary = idb->GetNumBoundaryVerts();
	const double gap = ShortestEdge(idb);
	const I few = idb->Refine(20);
	CheckMesh(idb, test);
	Check(few > 100 && few < 130, test, "unusual number of points");
	Check(ShortestEdge(idb) > 0.99 * gap, test, "vertices are too close");
	Check(Near(InteriorArea(idb), area, 1e-5), test, "area has changed");
	Check(idb->GetNumBoundaryVerts() == boundary, test, "boundary was split");

	// more than can be met everywhere
	cloud.Triangulate(idb);
	const I many = idb->Refine(33);
	CheckMesh(idb, test);
	Check(many > 300 && many < 400, test, "unusual number of points");
	Check(ShortestEdge(idb) > 0.99 * gap, test, "vertices are too close");

	// all points inside are too close to a long edge, they would only make thinner triangles
	Input<T, I> strip;
	strip.Rect(0, 0, 8, 1, 1);
	strip.Triangulate(idb);
	strip.Constrain(idb);
	Check(idb->Refine(20) == 0, test, "point is too close to an edge");
	CheckMesh(idb, test);

	// asking for more must not give up earlier
	Input<T, I> pair;
	pair.Rect(0, 0, 1, 1, 1);
	pair.Point(0.5, 0.5);
	pair.Point(0.501, 0.5);
	pair.Triangulate(idb);
	const I less = idb->Refine(20);
	pair.Triangulate(idb);
	Check(less > 10 && idb->Refine(45) > less, test, "too few points for a larger angle");
	CheckMesh(idb, test);

	// nothing asked for, nothing done
	cloud.Triangulate(idb);
	Check(idb->Refine(0) == 0, test, "points inserted without a limit");
	CheckMesh(idb, test);

	idb->Destroy();
}

template <typename T, typename I>
static void TestRefineArea()
{
	const char* test = "Refine area";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	Input<T, I> in;
	in.Rect(0, 0, 1, 1, 10);
	in.Triangulate(idb);
	in.Constrain(idb);
	Check(idb->Refine(20, (T)0.01) > 0, test, "no points inserted");
	CheckMesh(idb, test);

	bool small_enough = true;
	const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
	for (; f; f = f->next)
	{
		if (Area(f) > 0.010001)
			small_enough = false;
	}
	Check(small_enough, test, "area is not met");
	Check(WorstAngle(idb) > 19.99, test, "angle is not met");

	// angle too small to matter
	in.Triangulate(idb);
	const I plain = idb->Refine(0, (T)0.01);
	in.Triangulate(idb);
	Check(plain > 0 && idb->Refine(std::numeric_limits<T>::min(), (T)0.01) == plain, test, "tiny angle changes the result");

	// limited number of points
	in.Triangulate(idb);
	Check(idb->Refine(20, (T)0.001, 0, 0, 7) == 7, test, "7 points expected");
	CheckMesh(idb, test);
	Check(idb->Refine(20, (T)0.001, 0, 0, 0) == 0, test, "no points expected");
	Check(idb->Refine(20, (T)0.001, 0, 0, 5) == 5, test, "5 more points expected");
	CheckMesh(idb, test);
	Check(idb->GetNumAddedPoints() == 12, test, "12 points expected in total");

	// ends when indices do not fit in I
	if (sizeof(I) == 2)
	{
		Input<T, I> many;
		many.Random(1000, 6);
		many.Triangulate(idb);
		const I most = std::numeric_limits<I>::max() / 7 + 1;
		Check(idb->Refine(20, (T)0.00005) == most - many.NumPoints(), test, "wrong limit of index type");
		CheckMesh(idb, test);
	}

	idb->Destroy();
}

template <typename T, typename I>
static void TestRefineInterior()
{
	const char* test = "Refine interior";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	Input<T, I> in;
	in.Rect(0, 0, 4, 4, 8);
	in.Rect(1, 1, 3, 3, 4);
	in.Triangulate(idb);
	in.Constrain(idb);

	const I land = idb->FloodFill(false);
	const I sea = idb->GetNumPolygons() - land;
	const I num = idb->Refine(20, (T)0.05);
	CheckMesh(idb, test);
	Check(num > 0, test, "no points inserted");
	Check(Near(InteriorArea(idb), 12, 1e-4), test, "interior has changed");

	// interior goes first on the list
	I interior = 0;
	I at = 0;
	const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
	for (; f; f = f->next, at++)
	{
		if (f->IsInterior(0))
		{
			Check(at == interior, test, "interior is not listed first");
			interior++;
		}
	}
	Check(interior == land + 2 * num, test, "wrong number of interior triangles");
	Check(at - interior == sea, test, "exterior was refined");

	idb->Destroy();
}

struct Size
{
	double near_len; // at origin
	double grow;	 // per unit of distance from it
	int calls;
};

template <typename T, typename I>
static T EdgeLength(void* user, const typename IDelaBella2<T, I>::Vertex* v)
{
	Size* size = (Size*)user;
	size->calls++;
	return (T)(size->near_len + size->grow * std::sqrt((double)v->x * v->x + (double)v->y * v->y));
}

struct Stop
{
};

template <typename T, typename I>
static T StopLength(void* user, const typename IDelaBella2<T, I>::Vertex*)
{
	int* calls = (int*)user;
	if (++*calls == 100)
		throw Stop();
	return (T)0.05;
}

template <typename T, typename I>
static void TestRefineLength()
{
	const char* test = "Refine edge length";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	Size sizes[2] = {{0.1, 0, 0}, {0.02, 0.18, 0}};
	for (int s = 0; s < 2; s++)
	{
		// outline has to match, it is not refined
		Input<T, I> in;
		if (s == 0)
			in.Rect(-1, -1, 1, 1, 20);
		else
			in.Rect(-1, -1, 1, 1, 10);

		in.Triangulate(idb);
		in.Constrain(idb);
		const I num = idb->Refine(20, 0, EdgeLength<T, I>, &sizes[s]);
		Check(num > 0, test, "no points inserted");
		Check(sizes[s].calls == (int)(in.NumPoints() + num), test, "should be called once for every vertex");
		CheckMesh(idb, test);
		Check(WorstAngle(idb) > 19.99, test, "angle is not met");

		// edges relative to the length wanted there
		double sum = 0;
		int edges = 0;
		const typename IDelaBella2<T, I>::Simplex* f = idb->GetFirstDelaunaySimplex();
		for (; f; f = f->next)
		{
			for (int i = 0; i < 3; i++)
			{
				const typename IDelaBella2<T, I>::Vertex* a = f->v[(i + 1) % 3];
				const typename IDelaBella2<T, I>::Vertex* b = f->v[(i + 2) % 3];
				const double wanted = (EdgeLength<T, I>(&sizes[s], a) + EdgeLength<T, I>(&sizes[s], b)) / 2;
				sum += Dist(a, b) / wanted;
				edges++;
			}
		}
		Check(Near(sum / edges, 1, 0.05), test, "average length is wrong");
	}

	// everything done before an exception is kept
	Input<T, I> in;
	in.Rect(-1, -1, 1, 1, 10);
	in.Triangulate(idb);
	in.Constrain(idb);
	int calls = 0;
	bool caught = false;
	try
	{
		idb->Refine(20, 0, StopLength<T, I>, &calls);
	}
	catch (Stop&)
	{
		caught = true;
	}
	Check(caught && idb->GetNumAddedPoints() > 0, test, "exception is lost");
	CheckMesh(idb, test);

	idb->Destroy();
}

template <typename T, typename I>
static void TestRefineHard()
{
	const char* test = "Refine hard input";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	// constraints meeting at 1 degree, no points can help there
	Input<T, I> in;
	in.Point(0, 0);
	in.Point(1, 0);
	in.Point(std::cos(0.0174533), std::sin(0.0174533));
	in.Edge(0, 1);
	in.Edge(1, 2);
	in.Edge(2, 0);
	in.Triangulate(idb);
	in.Constrain(idb);
	Check(idb->Refine(30) >= 0, test, "failed");
	CheckMesh(idb, test);

	// nearly closed gap between constraints
	Input<T, I> gap;
	gap.Rect(0, 0, 1, 1, 5);
	gap.Rect(0.0005, 0.0005, 0.9995, 0.9995, 5);
	gap.Triangulate(idb);
	gap.Constrain(idb);
	Check(idb->Refine(30) >= 0, test, "failed");
	CheckMesh(idb, test);
	Check(NumFixedEdges(idb) == gap.NumEdges(), test, "constraint is missing");

	// points which differ only in the last digits, no room for another one between them
	Input<T, I> twins;
	twins.Point(1, 1);
	twins.Point(1 + 8 * (double)std::numeric_limits<T>::epsilon(), 1);
	twins.Rect(0, 0, 2, 2, 1);
	twins.Edge(0, 2);
	twins.Edge(0, 5);
	twins.Edge(1, 3);
	twins.Edge(1, 4);
	twins.Triangulate(idb);
	twins.Constrain(idb);
	Check(idb->Refine(30) == 0, test, "points inserted below resolution");
	CheckMesh(idb, test);

	// other functions still work
	Input<T, I> more;
	more.Rect(0, 0, 1, 1, 6);
	more.Edge(0, 12);
	more.Triangulate(idb);
	Check(idb->Refine(20) > 0, test, "no points inserted");
	more.Constrain(idb);
	CheckMesh(idb, test);
	Check(idb->FloodFill(false) > 0, test, "nothing inside");
	idb->Polygonize();
	Check(idb->Refine(25, (T)0.005) > 0, test, "no points inserted after Polygonize");
	CheckMesh(idb, test);

	// one polygon, but all of its triangles count
	Input<T, I> ring;
	for (int i = 0; i < 64; i++)
	{
		const double angle = i * 3.14159265358979323846 / 32;
		ring.Point(std::cos(angle), std::sin(angle));
	}
	ring.Triangulate(idb);
	const I num = idb->Refine(20, (T)0.005);
	ring.Triangulate(idb);
	idb->Polygonize();
	Check(num > 0 && idb->Refine(20, (T)0.005) == num, test, "Polygonize changes the result");
	CheckMesh(idb, test);

	idb->Destroy();
}

template <typename T, typename I>
static void TestRefineRandom()
{
	const char* test = "Refine random";
	IDelaBella2<T, I>* idb = IDelaBella2<T, I>::Create();

	for (int i = 0; i < 200; i++)
	{
		const int num = 30;
		Input<T, I> in;
		in.Random(num, 300 + i);
		for (int j = 0; j < num; j++)
			in.Edge(j, (j + 1) % num);

		in.Triangulate(idb);
		idb->ConstrainAndSplitEdges(in.NumEdges(), &in.ab[0], &in.ab[1], 0);
		idb->FloodFill(false);
		const double area = InteriorArea(idb);
		const I fixed = NumFixedEdges(idb);
		Check(idb->Refine(28) >= 0, test, "failed");
		CheckMesh(idb, test);
		Check(Near(InteriorArea(idb), area, 1e-5), test, "area has changed");
		Check(NumFixedEdges(idb) == fixed, test, "constraint was changed");
	}

	idb->Destroy();
}

template <typename T, typename I>
static void TestAll()
{
	TestTriangulate<T, I>();
	TestConstrain<T, I>();
	TestOutline<T, I>();
	TestCircle<T, I>();
	TestVoronoi<T, I>();
	TestPolygonize<T, I>();
	TestAddedPoints<T, I>();
	TestSplit<T, I>();
	TestSplitTouch<T, I>();
	TestSplitHard<T, I>();
	TestSplitReuse<T, I>();
	TestSplitRandom<T, I>();
	TestRefineAngle<T, I>();
	TestRefineArea<T, I>();
	TestRefineInterior<T, I>();
	TestRefineLength<T, I>();
	TestRefineHard<T, I>();
	TestRefineRandom<T, I>();
}

int main()
{
	TestAll<double, int32_t>();
	TestAll<float, int32_t>();
	TestAll<long double, int64_t>();
	TestAll<double, int16_t>();

	if (errors)
	{
		printf("%d errors\n", errors);
		return 1;
	}

	printf("all passed\n");
	return 0;
}
