# DelaBella
## 2D Exact Delaunay triangulation
<img alt="delabella" src="images/delabella.gif" width=100%>

- Bunch of credits must go to David for inventing such beautiful algorithm (Newton Apple Wrapper):

  http://www.s-hull.org/

- It is pretty well described in this paper:

  https://arxiv.org/ftp/arxiv/papers/1602/1602.04707.pdf

- Currently DelaBella makes use of adaptive-exact predicates by William C. Lenthe

  https://github.com/wlenthe/GeometricPredicates
  
## What you can do with DelaBella?

- Delaunay triangulations

  ![delaunay](images/delaunay.png)

- Voronoi diagrams

  ![voronoi](images/voronoi.png)

- Constrained Delaunay triangulations

  ![constraints](images/constraints.png)

- Interior / exterior detection based on constraint edges

  ![floodfill](images/floodfill.png)

- Refinement, points (cyan) are inserted to get rid of small angles. Outline was traced from the image above.

  ![refine](images/refine.png)

- The same, with length of edges given for every place

  ![length](images/length.png)

- Constraint edges which cross, a point (cyan) is inserted at every crossing

  ![crossing](images/crossing.png)

## Minimalistic DelaBella usage:

```cpp

#include "delabella.h"
// ...

	// somewhere in your code ...

	int POINTS = 1000000;

	typedef double MyCoord;

	struct MyPoint
	{
		MyCoord x;
		MyCoord y;
		// ...
	};

	MyPoint* cloud = new MyPoint[POINTS];

	srand(36341);

	// gen some random input
	for (int i = 0; i < POINTS; i++)
	{
		cloud[i].x = rand();
		cloud[i].y = rand();
	}

	IDelaBella2<MyCoord>* idb = IDelaBella2<MyCoord>::Create();

	int verts = idb->Triangulate(POINTS, &cloud->x, &cloud->y, sizeof(MyPoint));

	// if positive, all ok 
	if (verts>0)
	{
		int tris = idb->GetNumPolygons();
		const IDelaBella2<MyCoord>::Simplex* dela = idb->GetFirstDelaunaySimplex();
		for (int i = 0; i<tris; i++)
		{
			// do something with dela triangle 
			// ...
			dela = dela->next;
		}
	}
	else
	{
		// no points given or all points are colinear
		// make emergency call ...
	}

	delete[] cloud;
	idb->Destroy();

	// ...

```

## Inserting points:

`ConstrainAndSplitEdges()` inserts a point where two constraint edges cross, unless there is a vertex already. `Refine()` inserts points into triangles to improve their shape and size. Indices of new points follow the input points.

```cpp

#include <cmath>
#include "delabella.h"

typedef double MyCoord;

struct MyPoint { MyCoord x, y; };
struct MyEdge { int a, b; };

// optional, edges get longer with the distance from origin
MyCoord EdgeLength(void* user, const IDelaBella2<MyCoord>::Vertex* v)
{
	return 0.1 + 0.2 * std::sqrt(v->x * v->x + v->y * v->y);
}

void RefineOutline(int points, const MyPoint* cloud, int edges, const MyEdge* outline)
{
	IDelaBella2<MyCoord>* idb = IDelaBella2<MyCoord>::Create();

	if (idb->Triangulate(points, &cloud->x, &cloud->y, sizeof(MyPoint)) > 0)
	{
		// keeps edges which cross, use ConstrainEdges() if there are none
		idb->ConstrainAndSplitEdges(edges, &outline->a, &outline->b, sizeof(MyEdge));

		// only triangles inside of the outline are refined
		idb->FloodFill(false);

		// no angles below 20 degrees, where edges of the outline allow it
		idb->Refine(20);

		// size can be limited too, by area
		// idb->Refine(20, 0.5);

		// or by length of edges wanted at a given place
		// idb->Refine(20, 0, EdgeLength);

		// inserted points
		const int first = idb->GetNumInputPoints();
		const int added = idb->GetNumAddedPoints();
		for (int i = first; i < first + added; i++)
		{
			const IDelaBella2<MyCoord>::Vertex* v = idb->GetVertexByIndex(i);
			// do something with v->x, v->y
			// ...
		}
	}

	idb->Destroy();
}

```

Constraint and boundary edges are never split by `Refine()`, so divide long ones first, down to about the size of triangles wanted there. Otherwise triangles next to them stay larger and thinner than asked for. Angles stay small also where constraint edges meet at a small angle.

## On the go progress information for all lengthy functions

![terminal](images/terminal.gif)

## Benchmarks

![Benchmarks](./bench/bar1.svg)

For more tests and informations, including refinement, please see [Benchmarks](./bench/bench.md)
