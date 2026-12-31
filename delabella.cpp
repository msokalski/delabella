/*
DELABELLA - Delaunay triangulation library
Copyright (C) 2018-2022 GUMIX - Marcin Sokalski
*/

//#define DELABELLA_AUTOTEST

// in case of troubles, allows to see if any assert pops up.
// define it globally (like with -DDELABELLA_AUTOTEST)

// use fma() even where it is slow, it stays exact whatever the compiler does with other operations
// math.h of macOS takes that back on x86-64 without FMA instructions, products are split there
#undef FP_FAST_FMAF
#define FP_FAST_FMAF
#undef FP_FAST_FMA
#define FP_FAST_FMA
#undef FP_FAST_FMAL
#define FP_FAST_FMAL

#include <random>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <stdint.h>
#include <string.h>
#include <new>
#include <vector>
#include <ctime>

#include "delabella.h"
#include "predicates.h"

// benching hack, fixme!
uint64_t sorting_bench = 0;

#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#endif

static uint64_t uSec()
{
#ifdef _WIN32
	LARGE_INTEGER c;
	static LARGE_INTEGER f;
	static BOOL bf = QueryPerformanceFrequency(&f);
	QueryPerformanceCounter(&c);
	uint64_t n = c.QuadPart;
	uint64_t d = f.QuadPart;
	uint64_t m = 1000000;
	// calc microseconds = n*m/d carefully!
	// naive mul/div would work only for upto 5h on 1GHz freq
	// we exploit fact that m*d fits in uint64 (upto 18THz freq)
	// so n%d*m fits as well,
	return n / d * m + n % d * m / d;
#else
	timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return (uint64_t)ts.tv_sec * 1000000 + ts.tv_nsec / 1000;
#endif
}

template <typename T, typename I>
IDelaBella2<T, I>::~IDelaBella2()
{
}

template <typename T, typename I>
struct CDelaBella2 : IDelaBella2<T, I>
{
	CDelaBella2() : vert_map(0),
					vert_alloc(0),
					face_alloc(0),
					max_verts(0),
					max_faces(0),
					first_dela_face(0),
					first_hull_face(0),
					first_boundary_vert(0),
					first_internal_vert(0),
					inp_verts(0),
					out_verts(0),
					out_boundary_verts(0),
					polygons(0),
					out_hull_faces(0),
					unique_points(0),
					added_points(0),
					errlog_proc(0),
					errlog_file(0)
	{
	}

	struct Face;

	struct Iter : IDelaBella2<T, I>::Iterator
	{
	};

	struct Vert : IDelaBella2<T, I>::Vertex
	{
		static const T resulterrbound;

		static bool overlap(const Vert *v1, const Vert *v2)
		{
			return v1->x == v2->x && v1->y == v2->y;
		}

		/*
		bool operator<(const Vert &v) const
		{
			// assuming no dups
			// return this->x < v.x;

			// seams to work, but results in super slow triangulation on gamma+
			// return this->x < v.x || this->x == v.x && this->y < v.y;

			// reversing?
			// return this->x > v.x || this->x == v.x && this->y > v.y;

			// reversing paraboloid, somewhat faster without predicate
			{
				T ax = this->x+T(1.1);
				T ay = this->y+T(0.9);
				T bx = v.x+T(1.1);
				T by = v.y+T(0.9);
				T a = ax*ax+ay*ay;
				T b = bx*bx+by*by;
				if (a == b)
				{
					if (this->x > v.x || this->x == v.x && this->y > v.y)
						return true;
					return false;
				}
				return a > b;
			}

			// reversing paraboloid, speeds up: gam,sym,hex, bias (1.1,0.9) added mostly for sym to de-sym it
			{
				T dif = predicates::adaptive::sqrlendif2d(this->x + T(1.1), this->y + T(0.9), v.x + T(1.1), v.y + T(0.9));
				if (dif > 0)
					return true;
				if (dif < 0)
					return false;
				if (this->x > v.x || this->x == v.x && this->y > v.y)
					return true;
				return false;
			}


			{	// somewhat faster, poor compiler inlining?
				const T a = this->x * this->x + this->y * this->y;
				const T b = v.x * v.x + v.y * v.y;
				const T c = a - b;
				if (std::abs(c) > (a + b) * resulterrbound)
					return c < 0;
			}

			T dif = predicates::adaptive::sqrlendif2d(this->x, this->y, v.x, v.y);

			if (dif < 0)
				return true;
			if (dif > 0)
				return false;
			if (this->x < v.x || this->x == v.x && this->y < v.y)
				return true;
			return false;
		}
		*/
	};


	struct Face : IDelaBella2<T, I>::Simplex
	{
		static const T iccerrboundA;

		void RotateEdgeFlagsCCW() // <<
		{
			uint8_t f = this->flags;
			this->flags = ((f << 1) & 0b00110110) | ((f >> 2) & 0b00001001) | (f & 0b11000000);
		}

		void RotateEdgeFlagsCW() // >>
		{
			uint8_t f = this->flags;
			this->flags = ((f >> 1) & 0b00011011) | ((f << 2) & 0b00100100) | (f & 0b11000000);
		}

		void ToggleEdgeFixed(int at)
		{
			this->flags = (this->flags ^ (0b00001000 << at)) | (0b00000001 << at);
		}

		uint8_t GetEdgeBits(int at) const
		{
			return (this->flags >> at) & 0b00001001;
		}

		void SetEdgeBits(int at, uint8_t bits)
		{
			this->flags = (bits << at) | (this->flags & ~(0b00001001 << at));
		}

		static Face *Alloc(Face **from)
		{
			Face *f = *from;
			*from = (Face *)f->next;
			f->next = 0;
			return f;
		}

		void Free(Face **to)
		{
			this->next = *to;
			*to = this;
		}

		Face *Next(const Vert *p) const
		{
			if (this->v[0] == p)
				return (Face *)this->f[1];
			if (this->v[1] == p)
				return (Face *)this->f[2];
			if (this->v[2] == p)
				return (Face *)this->f[0];
			return 0;
		}

		bool signN() const
		{
			return 0 > predicates::adaptive::orient2d(
						   this->v[0]->x, this->v[0]->y,
						   this->v[1]->x, this->v[1]->y,
						   this->v[2]->x, this->v[2]->y);
		}

		bool sign0() const
		{
			return 0 == predicates::adaptive::orient2d(
							this->v[0]->x, this->v[0]->y,
							this->v[1]->x, this->v[1]->y,
							this->v[2]->x, this->v[2]->y);
		}

		bool dot0(const Vert &p) const
		{
			return predicates::adaptive::incircle(
					   p.x, p.y,
					   this->v[0]->x, this->v[0]->y,
					   this->v[1]->x, this->v[1]->y,
					   this->v[2]->x, this->v[2]->y) == 0;
		}

		bool dotP(const Vert &p) const
		{
			return predicates::adaptive::incircle(
					   p.x, p.y,
					   this->v[0]->x, this->v[0]->y,
					   this->v[1]->x, this->v[1]->y,
					   this->v[2]->x, this->v[2]->y) > 0;
		}

		bool dotN(const Vert &p) const
		{
			return predicates::adaptive::incircle(
					   p.x, p.y,
					   this->v[0]->x, this->v[0]->y,
					   this->v[1]->x, this->v[1]->y,
					   this->v[2]->x, this->v[2]->y) < 0;
		}

		bool dotNP(const Vert &p) /*const*/
		{
			{ // somewhat faster, poor compiler inlining?

				const T dx = this->v[2]->x;
				const T dy = this->v[2]->y;

				const T adx = p.x - dx;
				const T ady = p.y - dy;
				const T bdx = this->v[0]->x - dx;
				const T bdy = this->v[0]->y - dy;
				const T cdx = this->v[1]->x - dx;
				const T cdy = this->v[1]->y - dy;

				const T adxcdy = adx * cdy;
				const T adxbdy = adx * bdy;
				const T bdxcdy = bdx * cdy;
				const T bdxady = bdx * ady;
				const T cdxbdy = cdx * bdy;
				const T cdxady = cdx * ady;

				const T alift = adx * adx + ady * ady;
				const T blift = bdx * bdx + bdy * bdy;
				const T clift = cdx * cdx + cdy * cdy;

				const T dif_bdxcdy_cdxbdy = bdxcdy - cdxbdy;
				const T sum_abs_bdxcdy_cdxbdy = std::abs(bdxcdy) + std::abs(cdxbdy);

				const T det_a = alift * dif_bdxcdy_cdxbdy;
				const T det_b = blift * (cdxady - adxcdy);
				const T det_c = clift * (adxbdy - bdxady);

				const T det = det_a + det_b + det_c;

				const T permanent = sum_abs_bdxcdy_cdxbdy * alift + (std::abs(cdxady) + std::abs(adxcdy)) * blift + (std::abs(adxbdy) + std::abs(bdxady)) * clift;

				T errbound = iccerrboundA * permanent;
				if (std::abs(det) >= std::abs(errbound))
					return det <= 0;
			}

			return predicates::adaptive::incircle(
					   p.x, p.y,
					   this->v[0]->x, this->v[0]->y,
					   this->v[1]->x, this->v[1]->y,
					   this->v[2]->x, this->v[2]->y) <= 0;
		}
	};

	Vert *vert_alloc;
	Face *face_alloc;
	I *vert_map;
	I max_verts;
	I max_faces;

	Face *first_dela_face;
	Face *first_hull_face;
	Vert *first_boundary_vert;
	Vert *first_internal_vert;

	I inp_verts;
	I out_verts;
	I polygons;
	I out_hull_faces;
	I out_boundary_verts;
	I unique_points;
	I added_points; // inserted after Triangulate(), their indices follow input points

	T trans[2]; // experimental

	int (*errlog_proc)(void *file, const char *fmt, ...);
	void *errlog_file;

	I Prepare(I *start, Face **hull, I *out_hull_faces, Face **cache, uint64_t *sort_stamp, I stop)
	{
		//uint64_t time0 = uSec();

		//if (errlog_proc)
		//	errlog_proc(errlog_file, "[...] sorting vertices");

		I points = inp_verts;

		if (stop >= 0 && points > stop)
			points = stop;

		#if 0
		struct CMP
		{
			bool operator () (const Vert& l, const Vert& r) const
			{
				// reversing paraboloid, somewhat faster without predicate
				T ax = l.x + tx;
				T ay = l.y + ty;
				T bx = r.x + tx;
				T by = r.y + ty;
				T a = ax * ax + ay * ay;
				T b = bx * bx + by * by;
				if (a == b)
				{
					if (l.x > r.x || l.x == r.x && l.y > r.y)
						return true;
					return false;
				}
				return a > b;
			}

			const T tx, ty;
		} cmp = { trans[0], trans[1] };

		std::sort(vert_alloc, vert_alloc + points, cmp);
		#endif

		// rmove dups
		{
			vert_map[vert_alloc[0].i] = 0;

			I w = 0, r = 1; // skip initial no-dups block
			while (r < points && !Vert::overlap(vert_alloc + r, vert_alloc + w))
			{
				vert_map[vert_alloc[r].i] = r;
				w++;
				r++;
			}

			I d = w; // dup map
			w++;

			while (r < points)
			{
				vert_map[vert_alloc[r].i] = d; // add first dup in run
				r++;

				// skip dups
				while (r < points && Vert::overlap(vert_alloc + r, vert_alloc + r - 1))
				{
					vert_map[vert_alloc[r].i] = d; // add next dup in run
					r++;
				}

				// copy next no-dups block (in percent chunks?)
				while (r < points && !Vert::overlap(vert_alloc + r, vert_alloc + r - 1))
				{
					vert_map[vert_alloc[r].i] = w;
					vert_alloc[w++] = vert_alloc[r++];
				}

				d = w - 1;
			}

			// MAKE CRACK IN THE CRYSTAL
			// - move last point into front
			#if 1
			{
				if (w > 3)
				{
					const I tail = w - 1;
					Vert tmp = vert_alloc[tail];
					memmove(vert_alloc + 1, vert_alloc, sizeof(Vert)*tail);
					vert_alloc[0] = tmp;
					for (int i = 0; i < points; i++)
					{
						if (vert_map[i] == tail)
							vert_map[i] = 0;
						else
							vert_map[i]++;
					}
				}
			}
			#endif

			// insert a coarse sample first, then finer ones, each of them in sorted order
			// otherwise faces may become long and get replaced over and over, if there is much empty space
			const I step = 16;
			if (w > 64 * step && points == inp_verts)
			{
				Vert *sorted = (Vert *)malloc(sizeof(Vert) * (size_t)w);
				if (sorted) // it is only faster
				{
					memcpy(sorted, vert_alloc, sizeof(Vert) * (size_t)w);

					I size = 1;
					while (size < w / 64 / step)
						size *= step;
					size *= step;

					I num = 0;
					for (I skip = 0; size; skip = size, size /= step)
					{
						for (I j = 0; j < w; j += size)
						{
							if (skip && j % skip == 0)
								continue; // in one of previous samples
							vert_alloc[num] = sorted[j];
							sorted[j].i = num; // new position
							num++;
						}
					}

					for (I j = 0; j < points; j++)
						vert_map[j] = sorted[vert_map[j]].i;
					free(sorted);
				}
			}


			uint64_t time1 = uSec();

			sorting_bench = time1 - *sort_stamp;

			if (errlog_proc)
				errlog_proc(errlog_file, "\r[100] sorting vertices (%lld ms)\n", (time1 - *sort_stamp) / 1000);
			
			*sort_stamp = time1;

			if (points - w)
			{
				if (errlog_proc)
					errlog_proc(errlog_file, "[WRN] detected %d duplicates in xy array!\n", points - w);
				points = w;
			}
		}

		if (points < 3)
		{
			if (points == 2)
			{
				if (errlog_proc)
					errlog_proc(errlog_file, "[WRN] all input points are colinear, returning single segment!\n");
				first_boundary_vert = vert_alloc + 0;
				first_internal_vert = 0;
				vert_alloc[0].next = vert_alloc + 1;
				vert_alloc[1].next = 0;
			}
			else
			{
				if (errlog_proc)
					errlog_proc(errlog_file, "[WRN] all input points are identical, returning signle point!\n");
				first_boundary_vert = vert_alloc + 0;
				first_internal_vert = 0;
				vert_alloc[0].next = 0;
			}

			out_boundary_verts = points;
			return -points;
		}

		I i;
		Face f; // tmp
		f.v[0] = vert_alloc + 0;

		T lo_x = vert_alloc[0].x, hi_x = lo_x;
		T lo_y = vert_alloc[0].y, hi_y = lo_y;
		I lower_left = 0;
		I upper_right = 0;
		for (i = 1; i < 3; i++)
		{
			Vert *v = vert_alloc + i;
			f.v[i] = v;

			if (v->x < lo_x)
			{
				lo_x = v->x;
				lower_left = i;
			}
			else if (v->x == lo_x && v->y < vert_alloc[lower_left].y)
				lower_left = i;

			if (v->x > hi_x)
			{
				hi_x = v->x;
				upper_right = i;
			}
			else if (v->x == hi_x && v->y > vert_alloc[upper_right].y)
				upper_right = i;

			lo_y = v->y < lo_y ? v->y : lo_y;
			hi_y = v->y > hi_y ? v->y : hi_y;
		}

		int pro = 0;
		// skip until points are coplanar
		while (i < points && f.dot0(vert_alloc[i]))
		{
			if (i >= pro)
			{
				uint64_t p = (int)((uint64_t)100 * i / points);
				pro = (int)((p + 1) * points / 100);
				if (pro >= points)
					pro = (int)points - 1;
				if (i == points - 1)
				{
					p = 100;
				}
				if (errlog_proc)
					errlog_proc(errlog_file, "\r[%2d%s] convex hull triangulation ", p, p >= 100 ? "" : "%");
			}

			Vert *v = vert_alloc + i;

			if (v->x < lo_x)
			{
				lo_x = v->x;
				lower_left = i;
			}
			else if (v->x == lo_x && v->y < vert_alloc[lower_left].y)
				lower_left = i;

			if (v->x > hi_x)
			{
				hi_x = v->x;
				upper_right = i;
			}
			else if (v->x == hi_x && v->y > vert_alloc[upper_right].y)
				upper_right = i;

			lo_y = v->y < lo_y ? v->y : lo_y;
			hi_y = v->y > hi_y ? v->y : hi_y;

			i++;
		}

		I *vert_sub = 0;

		bool colinear = f.sign0(); // hybrid
		if (colinear)
		{
			vert_sub = (I *)malloc(sizeof(I) * ((size_t)i + 1));
			if (!vert_sub)
			{
				if (errlog_proc)
					errlog_proc(errlog_file, "[ERR] Not enough memory, shop for some more RAM. See you!\n");
				return 0;
			}

			for (I s = 0; s <= i; s++)
				vert_sub[s] = s;

			// choose x or y axis to sort verts (no need to be exact)
			if (hi_x - lo_x > hi_y - lo_y)
			{
				struct
				{
					bool operator()(const I &a, const I &b)
					{
						return less(vert_alloc[a], vert_alloc[b]);
					}

					bool less(const Vert &a, const Vert &b) const
					{
						return a.x < b.x;
					}

					Vert *vert_alloc;
				} c;

				c.vert_alloc = vert_alloc;
				std::sort(vert_sub, vert_sub + i, c);
			}
			else
			{
				struct
				{
					bool operator()(const I &a, const I &b)
					{
						return less(vert_alloc[a], vert_alloc[b]);
					}

					bool less(const Vert &a, const Vert &b) const
					{
						return a.y < b.y;
					}

					Vert *vert_alloc;
				} c;

				c.vert_alloc = vert_alloc;
				std::sort(vert_sub, vert_sub + i, c);
			}
		}
		else
		{
			// split to lower (below diag) and uppert (above diag) parts,
			// sort parts separately in opposite directions
			// mark part with Vert::sew temporarily

			for (I j = 0; j < i; j++)
			{
				if (j == lower_left)
				{
					// lower
					vert_alloc[j].sew = &f;
				}
				else if (j == upper_right)
				{
					// upper
					vert_alloc[j].sew = 0;
				}
				else
				{
					Vert *ll = vert_alloc + lower_left;
					Vert *ur = vert_alloc + upper_right;

					T dot = predicates::adaptive::orient2d(ll->x, ll->y, ur->x, ur->y, vert_alloc[j].x, vert_alloc[j].y);

					if (dot < 0)
					{
						// lower
						vert_alloc[j].sew = &f;
					}
					else
					{
						if (dot == 0)
						{
							int dbg = 1;
						}
#ifdef DELABELLA_AUTOTEST
						assert(dot > 0);
#endif
						// upper
						vert_alloc[j].sew = 0;
					}
				}
			}

			struct
			{
				// default to CW order (unlikely, if wrong, we will reverse using one=2 and two=1)

				bool operator()(const I &a, const I &b) const
				{
					return less(vert_alloc[a], vert_alloc[b]);
				}

				bool less(const Vert &a, const Vert &b) const
				{
					// if a is lower and b is upper, return true
					if (a.sew && !b.sew)
						return false;

					// if a is upper and b is lower, return false
					if (!a.sew && b.sew)
						return true;

					// actually we can compare coords directly
					if (a.sew)
					{
						// lower
						if (a.x > b.x)
							return true;
						if (a.x == b.x)
							return a.y > b.y;
						return false;
					}
					else
					{
						// upper
						if (a.x < b.x)
							return true;
						if (a.x == b.x)
							return a.y < b.y;
						return false;
					}

// otherwise
#ifdef DELABELLA_AUTOTEST
					assert(0);
#endif
					return false;
				}

				Vert *vert_alloc;
			} c;

			vert_sub = (I *)malloc(sizeof(I) * ((size_t)i + 1));
			if (!vert_sub)
			{
				if (errlog_proc)
					errlog_proc(errlog_file, "[ERR] Not enough memory, shop for some more RAM. See you!\n");
				return 0;
			}

			for (I s = 0; s <= i; s++)
				vert_sub[s] = s;

			c.vert_alloc = vert_alloc;
			std::sort(vert_sub, vert_sub + i, c);
		}

		*out_hull_faces = 0;

		// alloc faces only if we're going to create them
		if (i < points || !colinear)
		{
			I hull_faces = 2 * points - 4;
			*out_hull_faces = hull_faces;

			if (max_faces < hull_faces)
			{
				if (max_faces)
				{
					free(face_alloc);
					// delete[] face_alloc;
				}
				max_faces = 0;

				/*
				try
				{
					face_alloc = new Face[(size_t)hull_faces];
				}
				catch (...)
				{
					face_alloc = 0;
				}
				*/

				face_alloc = (Face *)malloc(sizeof(Face) * hull_faces);

				if (face_alloc)
					max_faces = hull_faces;
				else
				{
					free(vert_sub);

					if (errlog_proc)
						errlog_proc(errlog_file, "[ERR] Not enough memory, shop for some more RAM. See you!\n");
					return 0;
				}
			}

			face_alloc[0].flags = 0;
			for (I i = 1; i < hull_faces; i++)
			{
				face_alloc[i - 1].next = face_alloc + i;
				face_alloc[i].flags = 0;
			}
			face_alloc[hull_faces - 1].next = 0;

			*cache = face_alloc;
		}

		if (i == points)
		{
			if (errlog_proc)
			{
				// TODO:
				// this should be moved to end of Triangulate()
				// after printing final "[100] ... \n"
				if (colinear)
					errlog_proc(errlog_file, "[WRN] all input points are colinear\n");
				else
					errlog_proc(errlog_file, "[WRN] all input points are cocircular\n");
			}

			if (colinear)
			{
				// link verts into open list
				first_boundary_vert = vert_alloc + vert_sub[0];
				first_internal_vert = 0;
				out_boundary_verts = points;

				for (I j = 1; j < points; j++)
					vert_alloc[vert_sub[j - 1]].next = vert_alloc + vert_sub[j];
				vert_alloc[vert_sub[points - 1]].next = 0;

				free(vert_sub);
				return -points;
			}

			// we're almost done!
			// time to build final flat hull
			Face *next_p = Face::Alloc(cache);
			Face *next_q = Face::Alloc(cache);
			Face *prev_p = 0;
			Face *prev_q = 0;

			for (I j = 2; j < i; j++)
			{
				Face *p = next_p;
				p->v[0] = vert_alloc + vert_sub[0];
				p->v[1] = vert_alloc + vert_sub[j - 1];
				p->v[2] = vert_alloc + vert_sub[j];

				// mirrored
				Face *q = next_q;
				q->v[0] = vert_alloc + vert_sub[0];
				q->v[1] = vert_alloc + vert_sub[j];
				q->v[2] = vert_alloc + vert_sub[j - 1];

				if (j < i - 1)
				{
					next_p = Face::Alloc(cache);
					next_q = Face::Alloc(cache);
				}
				else
				{
					next_p = 0;
					next_q = 0;
				}

				p->f[0] = q;
				p->f[1] = next_p ? next_p : q;
				p->f[2] = prev_p ? prev_p : q;

				q->f[0] = p;
				q->f[1] = prev_q ? prev_q : p;
				q->f[2] = next_q ? next_q : p;

				prev_p = p;
				prev_q = q;
			}

			*hull = prev_q;
		}
		else
		{
			// time to build cone hull with i'th vertex at the tip and 0..i-1 verts in the base
			// build cone's base in direction it is invisible to cone's tip!

			f.v[0] = vert_alloc + vert_sub[0];
			f.v[1] = vert_alloc + vert_sub[1];
			f.v[2] = vert_alloc + vert_sub[2];

			int one = 1, two = 2;
			if (!f.dotNP(vert_alloc[vert_sub[i]]))
			{
				// if i-th vert can see the contour we will flip every face
				one = 2;
				two = 1;
			}

			Face *next_p = Face::Alloc(cache);
			Face *prev_p = 0;

			Face *first_q = 0;
			Face *next_q = Face::Alloc(cache);
			Face *prev_q = 0;

			for (I j = 2; j < i; j++)
			{
				Face *p = next_p;
				p->v[0] = vert_alloc + vert_sub[0];
				p->v[one] = vert_alloc + vert_sub[j - 1];
				p->v[two] = vert_alloc + vert_sub[j];

				Face *q;

				if (j == 2)
				{
					// first base triangle also build extra tip face
					q = Face::Alloc(cache);
					q->v[0] = vert_alloc + vert_sub[i];
					q->v[one] = vert_alloc + vert_sub[1];
					q->v[two] = vert_alloc + vert_sub[0];

					q->f[0] = p;
					q->f[one] = 0; // LAST_Q;
					q->f[two] = next_q;

					first_q = q;
					prev_q = q;
				}

				q = next_q;
				q->v[0] = vert_alloc + vert_sub[i];
				q->v[one] = vert_alloc + vert_sub[j];
				q->v[two] = vert_alloc + vert_sub[j - 1];

				next_q = Face::Alloc(cache);

				q->f[0] = p;
				q->f[one] = prev_q;
				q->f[two] = next_q;
				prev_q = q;

				p->f[0] = q;

				if (j < i - 1)
				{
					next_p = Face::Alloc(cache);
				}
				else
				{
					// last base triangle also build extra tip face
					q = next_q;
					q->v[0] = vert_alloc + vert_sub[i];
					q->v[one] = vert_alloc + vert_sub[0];
					q->v[two] = vert_alloc + vert_sub[i - 1];

					q->f[0] = p;
					q->f[one] = prev_q;
					q->f[two] = first_q;

					first_q->f[one] = q;

					next_p = 0;
					prev_q = q;
				}

				p->f[one] = next_p ? next_p : q;
				p->f[two] = prev_p ? prev_p : first_q;

				prev_p = p;
			}

			*hull = prev_q;

			i++;
		}

		free(vert_sub);

		*start = i;
		return points;
	}

	// private:
	// goes from faces around p towards q, until a face visible from q is found
	// returns null if that fails, only possible if coordinates are out of range
	static Face *WalkToVisible(Face *f, const Vert *p, const Vert &q)
	{
		static const int prev[3] = {2, 0, 1};
		static const int next[3] = {1, 2, 0};

		const Face *first = f;
		while (!f->signN())
		{
			f = f->Next(p);
			if (f == first)
				return 0;
		}

		while (f->dotNP(q))
		{
			// q is not inside of this face, or it would be visible
			int i = 0;
			while (i < 3 && !(predicates::adaptive::orient2d(f->v[next[i]]->x, f->v[next[i]]->y, f->v[prev[i]]->x, f->v[prev[i]]->y, q.x, q.y) > 0))
				i++;
			if (i == 3)
				return 0;

			f = (Face *)f->f[i];
			if (!f->signN())
			{
				// q is outside of all, and sees at least one of both faces at the boundary edge
				if (f->dotNP(q))
					return 0;
				return f;
			}
		}
		return f;
	}

	I Triangulate(I *other_faces, uint64_t* sort_stamp, I stop)
	{
		I i = 0;
		Face *hull = 0;
		I hull_faces = 0;
		Face *cache = 0;

		I points = Prepare(&i, &hull, &hull_faces, &cache, sort_stamp, stop);
		unique_points = points < 0 ? -points : points;
		if (points <= 0)
		{
			return points;
		}

		/////////////////////////////////////////////////////////////////////////
		// ACTUAL ALGORITHM

		/*
		// perf meters
		int seeds = 0;
		int grows = 0;
		*/

		int pro = 0;
		for (; i < points; i++)
		{
			if (i >= pro)
			{
				uint64_t p = (int)((uint64_t)100 * i / points);
				pro = (int)((p + 1) * points / 100);
				if (pro >= points)
					pro = (int)points - 1;
				if (i == points - 1)
					p = 100;
				if (errlog_proc)
					errlog_proc(errlog_file, "\r[%2d%s] convex hull triangulation ", p, p >= 100 ? "" : "%");
			}

			Vert *q = vert_alloc + i;
			Vert *p = vert_alloc + i - 1;
			Face *f = hull;

			// 1. FIND FIRST VISIBLE FACE
			//    simply iterate around last vertex using last added triange adjecency info
			while (/*++seeds &&*/ f->dotNP(*q))
			{
				f = f->Next(p);
				if (f == hull)
				{
					// if no visible face can be located at last vertex, walk to one
					f = WalkToVisible(hull, p, *q);
					if (f)
						break;

					// let's run through all faces (approximately last to first),
					// yes this is emergency fallback and should not ever happen.
					f = face_alloc + (intptr_t)2 * i - 4 - 1;
					while (/*++seeds &&*/ f->dotNP(*q))
					{
#ifdef DELABELLA_AUTOTEST

						if (f == face_alloc)
						{
							//dups test
							struct
							{
								bool operator () (const Vert& a, const Vert& b) const
								{
									return a.x == b.x ? a.y < b.y : a.x < b.x;
								}
							} dup;

							std::sort(vert_alloc, vert_alloc + points, dup);
							for (I d = 1; d < points; d++)
							{
								assert(vert_alloc[d - 1].x != vert_alloc[d].x ||
									vert_alloc[d - 1].y != vert_alloc[d].y);
							}
						}

						assert(f != face_alloc); // no face is visible? you must be kidding!
#endif
						f--;
					}
				}
			}

			// 2. DELETE VISIBLE FACES & ADD NEW ONES
			//    (we also build silhouette (vertex loop) between visible & invisible faces)

			I del = 0;
			I add = 0;

			// push first visible face onto stack (of visible faces)
			Face *stack = f;
			f->next = f; // old trick to use list pointers as 'on-stack' markers
			while (stack)
			{
				// pop, take care of last item ptr (it's not null!)
				f = stack;
				stack = (Face *)f->next;
				if (stack == f)
					stack = 0;
				f->next = 0;

				// copy parts of old face that we still need after removal
				Vert *fv[3] = {(Vert *)f->v[0], (Vert *)f->v[1], (Vert *)f->v[2]};
				Face *ff[3] = {(Face *)f->f[0], (Face *)f->f[1], (Face *)f->f[2]};

				// delete visible face
				f->Free(&cache);
				del++;

				// check all 3 neighbors
				for (int e = 0; e < 3; e++)
				{
					Face *n = ff[e];
					if (n && !n->next) // ensure neighbor is not processed yet & isn't on stack
					{
						// if neighbor is not visible we have slihouette edge
						if (/*++grows &&*/ n->dotNP(*q))
						{
							// build face
							add++;

							// ab: given face adjacency [index][],
							// it provides [][2] vertex indices on shared edge (CCW order)
							const static int ab[3][2] = {{1, 2}, {2, 0}, {0, 1}};

							Vert *a = fv[ab[e][0]];
							Vert *b = fv[ab[e][1]];

							Face *s = Face::Alloc(&cache);
							s->v[0] = a;
							s->v[1] = b;
							s->v[2] = q;

							s->f[2] = n;

							// change neighbour's adjacency from old visible face to cone side
							if (n->f[0] == f)
								n->f[0] = s;
							else if (n->f[1] == f)
								n->f[1] = s;
							else if (n->f[2] == f)
								n->f[2] = s;
#ifdef DELABELLA_AUTOTEST
							else
								assert(0);
#endif

							// build silhouette needed for sewing sides in the second pass
							a->sew = s;
							a->next = b;
						}
						else
						{
							// disjoin visible faces
							// so they won't be processed more than once

							if (n->f[0] == f)
								n->f[0] = 0;
							else if (n->f[1] == f)
								n->f[1] = 0;
							else if (n->f[2] == f)
								n->f[2] = 0;
#ifdef DELABELLA_AUTOTEST
							else
								assert(0);
#endif

							// push neighbor face, it's visible and requires processing
							n->next = stack ? stack : n;
							stack = n;
						}
					}
				}
			}

#ifdef DELABELLA_AUTOTEST
			// if add<del+2 hungry hull has consumed some point
			// that means we can't do delaunay for some under precission reasons
			// althought convex hull would be fine with it
			assert(add == del + 2);
#endif

			// 3. SEW SIDES OF CONE BUILT ON SLIHOUTTE SEGMENTS

			hull = face_alloc + (intptr_t)2 * i - 4 + 1; // last added face

			// last face must contain part of the silhouette
			// (edge between its v[0] and v[1])
			Vert *entry = (Vert *)hull->v[0];

			Vert *pr = entry;
			do
			{
				// sew pr<->nx
				Vert *nx = (Vert *)pr->next;
				pr->sew->f[0] = nx->sew;
				nx->sew->f[1] = pr->sew;
				pr = nx;
			} while (pr != entry);
		}

		// printf("seeds: %d, grows: %d\n", seeds, grows);

#ifdef DELABELLA_AUTOTEST
		assert(2 * i - 4 == hull_faces);
#endif

		for (I j = 0; j < points; j++)
		{
			vert_alloc[j].next = 0;
			vert_alloc[j].sew = 0;
		}

		I others = 0;

		i = 0;
		Face **prev_dela = &first_dela_face;
		Face **prev_hull = &first_hull_face;
		for (I j = 0; j < hull_faces; j++)
		{
			Face *f = face_alloc + j;

			// back-link all verts to some_face
			// yea, ~6x times, sorry
			((Vert *)f->v[0])->sew = f;
			((Vert *)f->v[1])->sew = f;
			((Vert *)f->v[2])->sew = f;

			if (f->signN())
			{
				f->index = i;		   // store index in dela list
				f->flags = 0b01000000; // interior
				*prev_dela = f;
				prev_dela = (Face **)&f->next;
				i++;
			}
			else
			{
				f->index = others;	   // store index in hull list (~ to mark it is not dela)
				f->flags = 0b10000000; // hull
				*prev_hull = f;
				prev_hull = (Face **)&f->next;
				others++;
			}
		}

		if (other_faces)
			*other_faces = others;

		*prev_dela = 0;
		*prev_hull = 0;

		// let's trace boudary contour, at least one vertex of first_hull_face
		// must be shared with dela face, find that dela face
		Iter it;
		Vert *v = (Vert *)first_hull_face->v[0];
		Face *t = (Face *)v->StartIterator(&it);
		Face *e = t; // end

		first_boundary_vert = (Vert *)v;
		out_boundary_verts = 1;

		while (1)
		{
			if (t->IsDelaunay())
			{
				int pr = it.around - 1;
				if (pr < 0)
					pr = 2;
				int nx = it.around + 1;
				if (nx > 2)
					nx = 0;

				Face *fpr = (Face *)t->f[pr];
				if (!fpr->IsDelaunay())
				{
					// let's move from: v to t->v[nx]
					v->next = t->v[nx];
					v = (Vert *)v->next;
					if (v == first_boundary_vert)
						break; // lap finished
					out_boundary_verts++;
					t = (Face *)t->StartIterator(&it, nx);
					e = t;
					continue;
				}
			}
			t = (Face *)it.Next();

#ifdef DELABELLA_AUTOTEST
			assert(t != e);
#endif
		}

		// link all other verts into internal list
		first_internal_vert = 0;
		Vert **prev_inter = &first_internal_vert;
		for (I j = 0; j < points; j++)
		{
			if (!vert_alloc[j].next)
			{
				Vert *next = vert_alloc + j;
				*prev_inter = next;
				prev_inter = (Vert **)&next->next;
			}
		}

		if (errlog_proc)
			errlog_proc(errlog_file, "\r[100] convex hull triangulation (%lld ms)\n", (uSec() - *sort_stamp) / 1000);

		return 3 * i;
	}

	bool ReallocVerts(I points)
	{
		inp_verts = points;
		added_points = 0;
		out_verts = 0;
		polygons = 0;

		first_dela_face = 0;
		first_hull_face = 0;
		first_boundary_vert = 0;

		if (max_verts < points)
		{
			if (max_verts)
			{
				free(vert_map);
				vert_map = 0;

				free(vert_alloc);
				// delete [] vert_alloc;
				vert_alloc = 0;
				max_verts = 0;
			}

			/*
			try
			{
				vert_alloc = new Vert[(size_t)points];
			}
			catch (...)
			{
				vert_alloc = 0;
			}
			*/

			vert_alloc = (Vert *)malloc(sizeof(Vert) * points);

			if (vert_alloc)
				vert_map = (I *)malloc(sizeof(I) * (size_t)points);

			if (vert_alloc && vert_map)
				max_verts = points;
			else
			{
				free(vert_alloc);
				vert_alloc = 0;

				if (errlog_proc)
					errlog_proc(errlog_file, "[ERR] Not enough memory, shop for some more RAM. See you!\n");
				return false;
			}
		}

		return true;
	}

	// private
	// can stop at the first fixed edge
	Face *FindConstraintOffenders(Vert *va, Vert *vb, Face ***ptail, Vert **restart, bool until_fixed = false)
	{
		static const int rotate[3][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}};
		static const int other_vert[3][2] = {{1, 2}, {2, 0}, {0, 1}};

		// returns list of faces!
		// with Face::index replaced with vertex indice opposite to the offending edge
		// (we are about to change triangulation after all so indexes will change as well)
		// and it's safe for detrimination of dela/hull (sign is preserved)

		Face *list = 0;
		Face **tail = &list;

		Iter it;

		Face *first = (Face *)va->StartIterator(&it);
		Face *face = first;

		// find first face around va, containing offending edge
		Vert *v0;
		Vert *v1;
		Face *N = 0;
		int a, b, c;

		while (1)
		{
			if (!face->IsDelaunay())
			{
				face = (Face *)it.Next();
#ifdef DELABELLA_AUTOTEST
				assert(face != first);
#endif
				continue;
			}

			a = it.around;
			b = other_vert[a][0];
			v0 = (Vert *)(face->v[b]);
			if (v0 == vb)
			{
				*tail = 0;
				*ptail = list ? tail : 0;
				return list; // ab is already there
			}

			c = other_vert[a][1];
			v1 = (Vert *)(face->v[c]);
			if (v1 == vb)
			{
				*tail = 0;
				*ptail = list ? tail : 0;
				return list; // ab is already there
			}

			T a0b = predicates::adaptive::orient2d(va->x, va->y, v0->x, v0->y, vb->x, vb->y);
			T a1b = predicates::adaptive::orient2d(va->x, va->y, v1->x, v1->y, vb->x, vb->y);

			if (a0b <= 0 && a1b >= 0)
			{
				// note:
				// check co-linearity only if v0,v1 are pointing
				// to the right direction (from va to vb)

				if (a0b == 0)
				{
					*restart = v0;
					*tail = 0;
					*ptail = list ? tail : 0;
					return list;
				}

				if (a1b == 0)
				{
					*restart = v1;
					*tail = 0;
					*ptail = list ? tail : 0;
					return list;
				}

				// offending edge!
				N = (Face *)face;
				break;
			}

			face = (Face *)it.Next();

#ifdef DELABELLA_AUTOTEST
			assert(face != first);
#endif
		}

		while (1)
		{
			if (a)
			{
				// rotate N->v[] and N->f 'a' times 'backward' such offending edge appears opposite to v[0]
				const int *r = rotate[a];

				Vert *v[3] = {(Vert *)N->v[0], (Vert *)N->v[1], (Vert *)N->v[2]};
				N->v[0] = v[r[0]];
				N->v[1] = v[r[1]];
				N->v[2] = v[r[2]];

				Face *f[3] = {(Face *)N->f[0], (Face *)N->f[1], (Face *)N->f[2]};
				N->f[0] = f[r[0]];
				N->f[1] = f[r[1]];
				N->f[2] = f[r[2]];

				// if (classify)
				{
					// rotate face_bits!
					if (a == 1)
						N->RotateEdgeFlagsCW();
					else // a==2
						N->RotateEdgeFlagsCCW();
				}
			}

			// add edge
			*tail = N;
			tail = (Face **)&N->next;

			if (until_fixed && N->IsEdgeFixed(0))
			{
				*restart = 0;
				*tail = 0;
				*ptail = tail;
				return list;
			}

			// what is our next face?
			Face *F = (Face *)(N->f[0]);
			int d, e, f;

			if (F->f[0] == N)
			{
				d = 0;
				e = 1;
				f = 2;
			}
			else if (F->f[1] == N)
			{
				d = 1;
				e = 2;
				f = 0;
			}
			else
			{
				d = 2;
				e = 0;
				f = 1;
			}

			Vert *vr = (Vert *)(F->v[d]);

			if (vr == vb)
			{
				*restart = 0;
				*tail = 0;
				*ptail = list ? tail : 0;
				return list;
			}

			// is vr above or below ab ?
			T abr = predicates::adaptive::orient2d(va->x, va->y, vb->x, vb->y, vr->x, vr->y);

			if (abr == 0)
			{
				*restart = vr;
				*tail = 0;
				*ptail = list ? tail : 0;
				return list;
			}

			if (abr > 0)
			{
				// above: de edge (a' = f vert)
				a = f;
				v0 = (Vert *)F->v[d];
				v1 = (Vert *)F->v[e];
				N = F;
			}
			else
			{
				// below: fd edge (a' = e vert)
				a = e;
				v0 = (Vert *)F->v[f];
				v1 = (Vert *)F->v[d];
				N = F;
			}
		}

#ifdef DELABELLA_AUTOTEST
		assert(0);
#endif
		*restart = 0;
		*ptail = 0;
		return 0;
	}

	// private:
	bool FindEdgeFaces(const Vert *v1, const Vert *v2, Face *twin[2], int opposed[2])
	{
		static const int prev[3] = {2, 0, 1};
		static const int next[3] = {1, 2, 0};

		Iter it;
		Face *f = (Face *)v1->StartIterator(&it);
		Face *e = f;
		do
		{
			if (f->v[prev[it.around]] == v2)
			{
				// at least one of them must be dela, it will appear as twin[0]
				if (f->IsDelaunay())
				{
					twin[0] = f;
					opposed[0] = next[it.around];
					twin[1] = (Face *)it.Next();
					opposed[1] = prev[it.around];

#ifdef DELABELLA_AUTOTEST
					assert(twin[0]->f[opposed[0]] == twin[1]);
					assert(twin[1]->f[opposed[1]] == twin[0]);
#endif

					return true;
				}

				Face *tmp_f = f;
				int tmp_op = next[it.around];
				f = (Face *)it.Next();

				if (f->IsDelaunay())
				{
					twin[0] = f;
					opposed[0] = prev[it.around];
					twin[1] = tmp_f;
					opposed[1] = tmp_op;

#ifdef DELABELLA_AUTOTEST
					assert(twin[0]->f[opposed[0]] == twin[1]);
					assert(twin[1]->f[opposed[1]] == twin[0]);
#endif

					return true;
				}
			}
			else
				f = (Face *)it.Next();
		} while (f != e);

		return false;
	}

	// private:
	void ConstrainEdge(Vert *va, Vert *vc, int &unfixed)
	{
		do
		{
			// 1. Make list of offenders
			Face **tail = 0;
			Vert *restart = 0;
			Face *list = FindConstraintOffenders(va, vc, &tail, &restart);

			if (!list)
			{
				if (restart)
				{
					// if (classify)
					{
						Face *nf[2];
						int op[2];

#ifdef DELABELLA_AUTOTEST
						assert(FindEdgeFaces(va, restart, nf, op));
#else
						FindEdgeFaces(va, restart, nf, op);
#endif

						nf[0]->ToggleEdgeFixed(op[0]);
						nf[1]->ToggleEdgeFixed(op[1]);
					}

					va = restart;
					continue;
				}

				// if (classify)
				{
					Face *nf[2];
					int op[2];

#ifdef DELABELLA_AUTOTEST
					assert(FindEdgeFaces(va, vc, nf, op));
#else
					FindEdgeFaces(va, vc, nf, op);
#endif

					nf[0]->ToggleEdgeFixed(op[0]);
					nf[1]->ToggleEdgeFixed(op[1]);
				}
			}

			Face *flipped = 0;

			Vert *vb = restart ? restart : vc;

			// will we relink'em back to dela and replace indexes?

			// 2. Repeatedly until there are no offenders on the list
			// - remove first edge from the list of offenders
			// - if it forms concave quad diagonal, push it back to the list of offenders
			// - otherwise do flip then:
			//   - if flipped diagonal still intersects ab, push it back to the list of offenders
			//   - otherwise push it to the list of flipped edges
			while (list)
			{
				const int a = 0, b = 1, c = 2;

				Face *N = list;
				list = (Face *)N->next;
				N->next = 0;

				Vert *v0 = (Vert *)(N->v[b]);
				Vert *v1 = (Vert *)(N->v[c]);

				Face *F = (Face *)(N->f[a]);
				int d, e, f;

				if (F->f[0] == N)
				{
					d = 0;
					e = 1;
					f = 2;
				}
				else if (F->f[1] == N)
				{
					d = 1;
					e = 2;
					f = 0;
				}
				else
				{
					d = 2;
					e = 0;
					f = 1;
				}

				Vert *v = (Vert *)N->v[0]; // may be not same as global va (if we have had a skip)
				Vert *vr = (Vert *)(F->v[d]);

				// is v,v0,vr,v1 a convex quad?
				T v0r = predicates::adaptive::orient2d(v->x, v->y, v0->x, v0->y, vr->x, vr->y);
				T v1r = predicates::adaptive::orient2d(v->x, v->y, v1->x, v1->y, vr->x, vr->y);

				if (v0r >= 0 || v1r <= 0)
				{
					// CONCAVE CUNT!
					*tail = N;
					tail = (Face **)&N->next;
					continue;
				}

#ifdef DELABELLA_AUTOTEST
				assert(v0r < 0 && v1r > 0);
#endif

				// if (classify)
				{
					if (N->IsEdgeFixed(a))
					{
						unfixed++;
#ifdef DELABELLA_AUTOTEST
						assert(F->IsEdgeFixed(d));
					}
					else
					{
						assert(!F->IsEdgeFixed(d));
#endif
					}
				}

				// it's convex, xa already checked
				// if (l_a0r < r_a0r && l_a1r > r_a1r)
				{
					if (f == 0)
					{
						/*           *                             *
							   va*  / \                      va*  / \
								  \/   \                        \/   \
								  /\ O  \                       /\ O  \
							   v /  \    \v0                 v /  \    \v0
								*----\----*---------*	      *----\----*---------*
							   / \a   \ b/f\      q/	     / \'-,c\   a\      q/
							  /   \  N \/   \  Q  /   -->   /   \f '-, N  \  Q  /
							 /  P  \   /\ F  \   /		   /  P  \  F '-, b\   /
							/p      \c/e \   d\ /		  /p      \e   \d'-,\ /
						   *---------*----+----*		 *---------*----\----*
									v1     \     vr		           v1    \    vr
											*vb                           *vb
						*/

						Face *O = (Face *)N->f[c];
						Face *P = (Face *)(N->f[b]);
						Face *Q = (Face *)(F->f[e]);

						// bad if O==P
						// int p = P->f[0] == N ? 0 : P->f[1] == N ? 1 : 2;
						// we have to look for Nac edge
						int p = P->v[0] == v ? 2 : P->v[1] == v ? 0 : 1;

						// int q = Q->f[0] == F ? 0 : Q->f[1] == F ? 1 : 2;
						// look for Fdf edge
						int q = Q->v[0] == vr ? 2 : Q->v[1] == vr ? 0 : 1;

						// do flip
						N->v[a] = v0;
						N->v[b] = vr;
						N->v[c] = v;
						N->f[a] = F;
						N->f[b] = O;
						N->f[c] = Q;
						F->v[f] = v; // from v0
						F->f[d] = P; // from N
						F->f[e] = N; // from Q
						P->f[p] = F; // from N
						Q->f[q] = N; // from F

						v0->sew = N;
						v1->sew = F;

						// if (classify)
						{
							// TRANSFER bits:
							// N->b -> F->d
							// N->c -> N->b
							// F->e -> N->c

							F->SetEdgeBits(d, N->GetEdgeBits(b));
							N->SetEdgeBits(b, N->GetEdgeBits(c));
							N->SetEdgeBits(c, F->GetEdgeBits(e));

							if (v == va && vr == vb)
							{
								// set N->a & F->e
								N->SetEdgeBits(a, 0b00001001);
								F->SetEdgeBits(e, 0b00001001);
							}
							else
							{
								// clear N->a & F->e
								N->SetEdgeBits(a, 0);
								F->SetEdgeBits(e, 0);
							}
						}
					}
					else // e==0, (or d==0 but we don't care about it)
					{
						/*           *						       *
									/p\						      /p\
								   /   \					     /   \
								  /  P  \					    /  P  \
							   v /       \ v0                v /       \ v0
								*---------*          	      *---------*
							   / \a  N  b/f\         	     / \'-,e    f\
						 va*__/___\_____/___\__*vb --> va*__/___\b '-, F__\__*vb
							 /     \   /  F  \             /     \  N '-, d\
							/   O   \c/e     d\  		  /   O   \a    c'-,\
						   *---------*---------*		 *---------*---------*
								   v1 \       / vr		         v1 \       / vr
									   \  Q  /                       \  Q  /
										\   /						  \   /
										 \q/						   \q/
										  *							    *
						*/

						Face *O = (Face *)N->f[b];

						Face *P = (Face *)(N->f[c]);
						Face *Q = (Face *)(F->f[f]);
						
						// int p = P->f[0] == N ? 0 : P->f[1] == N ? 1 : 2;
						// look for Nba edge
						int p = P->v[0] == v0 ? 2 : P->v[1] == v0 ? 0 : 1;

						//int q = Q->f[0] == F ? 0 : Q->f[1] == F ? 1 : 2;
						// look for Fed edge
						int q = Q->v[0] == v1 ? 2 : Q->v[1] == v1 ? 0 : 1;

						// do flip
						N->v[a] = v1;
						N->v[b] = v;
						N->v[c] = vr;
						N->f[a] = F;
						N->f[b] = Q;
						N->f[c] = O;
						F->v[e] = v; // from v1
						F->f[d] = P; // from N
						F->f[f] = N; // from Q
						P->f[p] = F; // from N
						Q->f[q] = N; // from F

						v0->sew = F;
						v1->sew = N;

						// if (classify)
						{
							// TRANSFER bits:
							// N->c -> F->d
							// N->b -> N->c
							// F->f -> N->b
							// F->e -> F->e

							F->SetEdgeBits(d, N->GetEdgeBits(c));
							N->SetEdgeBits(c, N->GetEdgeBits(b));
							N->SetEdgeBits(b, F->GetEdgeBits(f));

							if (v == va && vr == vb)
							{
								// set N->a & F->f
								N->SetEdgeBits(a, 0b00001001);
								F->SetEdgeBits(f, 0b00001001);
							}
							else
							{
								N->SetEdgeBits(a, 0);
								F->SetEdgeBits(f, 0);
							}
						}
					}

					// if v and vr are on strongly opposite sides of the edge
					// push N's edge back to offenders otherwise push to the new edges

					if (va == v || vr == vb)
					{

						// resolved!
						N->next = flipped;
						flipped = N;
					}
					else
					{
						// check if v and vr are on the same side of a--b
						T abv = predicates::adaptive::orient2d(va->x, va->y, vb->x, vb->y, v->x, v->y);
						T abr = predicates::adaptive::orient2d(va->x, va->y, vb->x, vb->y, vr->x, vr->y);

						if (abv >= 0 && abr >= 0 || abv <= 0 && abr <= 0)
						{
							// resolved
							N->next = flipped;
							flipped = N;
						}
						else
						{
							// unresolved
							*tail = N;
							tail = (Face **)&N->next;
						}
					}
				}
			}

			// 3. Repeatedly until no flip occurs
			// for every edge from new edges list,
			// if 2 triangles sharing the edge violates delaunay criterion
			// do diagonal flip

			while (1)
			{
				bool no_flips = true;
				Face *N = flipped;
				while (N)
				{
					if (N->v[1] == va && N->v[2] == vb || N->v[1] == vb && N->v[2] == va)
					{
						N = (Face *)N->next;
						continue;
					}

					const int a = 0, b = 1, c = 2;

					Vert *v0 = (Vert *)(N->v[b]);
					Vert *v1 = (Vert *)(N->v[c]);

					Face *F = (Face *)(N->f[a]);
					int d, e, f;

					if (F->f[0] == N)
					{
						d = 0;
						e = 1;
						f = 2;
					}
					else if (F->f[1] == N)
					{
						d = 1;
						e = 2;
						f = 0;
					}
					else
					{
						d = 2;
						e = 0;
						f = 1;
					}

					Vert *v = (Vert *)N->v[0];
					Vert *vr = (Vert *)(F->v[d]);

					// fixed by calling F->cross()
					// bool np = N->dotP(*vr);
					// bool fp = F->dotP(*v);
					// assert(np && fp || !np && !fp);

					// can we check if it was flipped last time?
					// if ((N->index & 0x40000000) == 0)
					if (N->dotP(*vr) /* || F->dotP(*v)*/)
					{
						// if (classify)
						{
							// check if N->a or F->d is marked as fixed
							// it should not ever happen -- i think

							// ... but if it does happen
							// remember we've broken fixed edge
							// then display warning right before we return

							if (N->IsEdgeFixed(a))
							{
								printf("IT DOES HAPPEN!\n");
								unfixed++;
#ifdef DELABELLA_AUTOTEST
								assert(F->IsEdgeFixed(d));
							}
							else
							{
								assert(!F->IsEdgeFixed(d));
#endif
							}
						}

						no_flips = false;

						if (f == 0)
						{
							Face *O = (Face *)N->f[c];
							Face *P = (Face *)(N->f[b]);
							Face *Q = (Face *)(F->f[e]);

							// bad if O==P
							// int p = P->f[0] == N ? 0 : P->f[1] == N ? 1 : 2;
							// we have to look for Nac edge
							int p = P->v[0] == v ? 2 : P->v[1] == v ? 0 : 1;

							// int q = Q->f[0] == F ? 0 : Q->f[1] == F ? 1 : 2;
							// look for Fdf edge
							int q = Q->v[0] == vr ? 2 : Q->v[1] == vr ? 0 : 1;

							// do flip
							N->v[a] = v0;
							N->v[b] = vr;
							N->v[c] = v;
							N->f[a] = F;
							N->f[b] = O;
							N->f[c] = Q;
							F->v[f] = v; // from v0
							F->f[d] = P; // from N
							F->f[e] = N; // from Q
							P->f[p] = F; // from N
							Q->f[q] = N; // from F

							v0->sew = N;
							v1->sew = F;

							// if (classify)
							{
								// TRANSFER bits:
								// N->b -> F->d
								// N->c -> N->b
								// F->f -> F->f
								// F->e -> N->c

								F->SetEdgeBits(d, N->GetEdgeBits(b));
								N->SetEdgeBits(b, N->GetEdgeBits(c));
								N->SetEdgeBits(c, F->GetEdgeBits(e));

								// clear N->a & F->e
								N->SetEdgeBits(a, 0);
								F->SetEdgeBits(e, 0);
							}
						}
						else
						{
							Face *O = (Face *)N->f[b];
							Face *P = (Face *)(N->f[c]);
							Face *Q = (Face *)(F->f[f]);

							// int p = P->f[0] == N ? 0 : P->f[1] == N ? 1 : 2;
							// look for Nba edge
							int p = P->v[0] == v0 ? 2 : P->v[1] == v0 ? 0 : 1;

							//int q = Q->f[0] == F ? 0 : Q->f[1] == F ? 1 : 2;
							// look for Fed edge
							int q = Q->v[0] == v1 ? 2 : Q->v[1] == v1 ? 0 : 1;																		

							// do flip
							N->v[a] = v1;
							N->v[b] = v;
							N->v[c] = vr;
							N->f[a] = F;
							N->f[b] = Q;
							N->f[c] = O;
							F->v[e] = v; // from v1
							F->f[d] = P; // from N
							F->f[f] = N; // from Q
							P->f[p] = F; // from N
							Q->f[q] = N; // from F

							v0->sew = F;
							v1->sew = N;

							// if (classify)
							{
								// TRANSFER bits:
								// N->c -> F->d
								// N->b -> N->c
								// F->f -> N->b
								// F->e -> F->e

								F->SetEdgeBits(d, N->GetEdgeBits(c));
								N->SetEdgeBits(c, N->GetEdgeBits(b));
								N->SetEdgeBits(b, F->GetEdgeBits(f));

								// clear N->a & F->f
								N->SetEdgeBits(a, 0);
								F->SetEdgeBits(f, 0);
							}
						}

						// can we un-mark not flipped somehow?
						// N->index &= 0x3fffffff;
						// F->index &= 0x3fffffff;
					}
					else
					{
						// can we mark it as not flipped somehow?
						// N->index |= 0x40000000;
					}

					N = (Face *)N->next;
				}

				if (no_flips)
					break;
			}

			va = restart;
		} while (va);
	}

	virtual I ConstrainEdges(I edges, const I *pa, const I *pb, size_t advance_bytes)
	{
		if (advance_bytes == 0)
			advance_bytes = 2 * sizeof(I);

		if (!first_dela_face)
			return 0;

		int unfixed = 0;

		uint64_t time0 = uSec();

		int pro = 0;
		for (I con = 0; con < edges; con++)
		{
			if (con >= pro)
			{
				uint64_t p = (int)((uint64_t)100 * con / edges);
				pro = (int)((p + 1) * edges / 100);
				if (pro >= edges)
					pro = (int)edges - 1;
				if (con == edges - 1)
					p = 100;
				if (errlog_proc)
					errlog_proc(errlog_file, "\r[%2d%s] constraining ", p, p >= 100 ? "" : "%");
			}

			I a = *(const I *)((const char *)pa + (intptr_t)con * advance_bytes);
			I b = *(const I *)((const char *)pb + (intptr_t)con * advance_bytes);

			if (a == b)
				continue;

			// current
			Vert *va = (Vert *)GetVertexByIndex(a);
			if (!va)
				continue;

			// destination
			Vert *vc = (Vert *)GetVertexByIndex(b);
			if (!vc)
				continue;

			ConstrainEdge(va, vc, unfixed);
		}

		// clean up the mess we've made with dela faces list !!!
		I hull_faces = 2 * unique_points - 4;
		Face **tail = &first_dela_face;
		I index = 0;
		for (I i = 0; i < hull_faces; i++)
		{
			if (face_alloc[i].IsDelaunay())
			{
				*tail = face_alloc + i;
				tail = (Face **)&face_alloc[i].next;
				face_alloc[i].index = index++;
			}
		}
		*tail = 0;

		polygons = index;

		if (errlog_proc)
		{
			errlog_proc(errlog_file, "\r[100] constraining (%lld ms)\n", (uSec() - time0) / 1000);
			if (unfixed)
				errlog_proc(errlog_file, "\r[WRN] %d crossing edges detected - unfixed\n", unfixed);
		}

		return polygons;
	}

	// private:
	// number of points which can be added before indices overflow, see Triangulate()
	I GetSpareIndices() const
	{
		const I most = std::numeric_limits<I>::max() / 7 + 1;
		const I used = inp_verts + added_points;
		if (used >= most)
			return 0;
		return most - used;
	}

	// moves vertices and faces to larger arrays
	bool GrowStorage(I add)
	{
		const I old_verts = unique_points;
		const I old_faces = 2 * unique_points - 4;
		const I new_verts = inp_verts + added_points + add; // counts duplicates too, same as vert_map
		const I new_faces = old_faces + 2 * add;

		Vert *va = (Vert *)malloc(sizeof(Vert) * (size_t)new_verts);
		Face *fa = (Face *)malloc(sizeof(Face) * (size_t)new_faces);
		I *vm = (I *)malloc(sizeof(I) * (size_t)new_verts);

		if (!va || !fa || !vm)
		{
			free(va);
			free(fa);
			free(vm);
			return false;
		}

		memcpy((void *)va, (const void *)vert_alloc, sizeof(Vert) * (size_t)old_verts);
		memcpy((void *)fa, (const void *)face_alloc, sizeof(Face) * (size_t)old_faces);
		memcpy(vm, vert_map, sizeof(I) * (size_t)(inp_verts + added_points));

		for (I i = 0; i < old_verts; i++)
		{
			if (va[i].next)
				va[i].next = va + ((Vert *)va[i].next - vert_alloc);
			va[i].sew = fa + ((Face *)va[i].sew - face_alloc);
		}

		for (I i = 0; i < old_faces; i++)
		{
			for (int j = 0; j < 3; j++)
			{
				fa[i].v[j] = va + ((Vert *)fa[i].v[j] - vert_alloc);
				fa[i].f[j] = fa + ((Face *)fa[i].f[j] - face_alloc);
			}
			if (fa[i].next)
				fa[i].next = fa + ((Face *)fa[i].next - face_alloc);
		}

		if (first_boundary_vert)
			first_boundary_vert = va + (first_boundary_vert - vert_alloc);
		if (first_internal_vert)
			first_internal_vert = va + (first_internal_vert - vert_alloc);
		if (first_dela_face)
			first_dela_face = fa + (first_dela_face - face_alloc);
		if (first_hull_face)
			first_hull_face = fa + (first_hull_face - face_alloc);

		free(vert_alloc);
		free(face_alloc);
		free(vert_map);

		vert_alloc = va;
		face_alloc = fa;
		vert_map = vm;
		max_verts = new_verts;
		max_faces = new_faces;

		return true;
	}

	// rebuilds face lists and indices, interior faces go first
	void ListFaces()
	{
		first_dela_face = 0;
		first_hull_face = 0;
		polygons = out_verts / 3;

		Face **tail = &first_dela_face;
		Face **hull_tail = &first_hull_face;
		const I faces = 2 * unique_points - 4;
		I dela = 0;
		I hull = 0;

		for (int pass = 0; pass < 2; pass++)
		{
			for (I i = 0; i < faces; i++)
			{
				Face *f = face_alloc + i;
				const bool land = (f->flags & 0b01000000) != 0;

				if (!f->IsDelaunay())
				{
					if (pass == 0)
					{
						*hull_tail = f;
						hull_tail = (Face **)&f->next;
						f->index = hull++;
					}
				}
				else if (land == (pass == 0))
				{
					*tail = f;
					tail = (Face **)&f->next;
					f->index = dela++;
				}
			}
		}
		*tail = 0;
		*hull_tail = 0;
	}

	// private:
	// face index values used while inserting points, ListFaces() restores the indices
	enum
	{
		IDX_NONE = 0,
		IDX_CAVITY = -1,
		IDX_EXCLUDED = -2,
		IDX_QUEUED = -3
	};

	struct RimEdge
	{
		Face *in;	 // face inside of the cavity
		int at;		 // its edge
		Face *out;	 // face on the other side
		Vert *a, *b; // edge vertices, cavity is to the right of a->b
		uint8_t bits;
	};

	// faces to be replaced by the ones around a new vertex
	struct Cavity
	{
		std::vector<Face *> faces;
		std::vector<Face *> excluded; // must stay, new vertex does not see all of them
		std::vector<RimEdge> rim;
		std::vector<Face *> fan; // faces around the last inserted vertex
	};

	static int NextOf(int i)
	{
		if (i == 2)
			return 0;
		return i + 1;
	}

	static int PrevOf(int i)
	{
		if (i == 0)
			return 2;
		return i - 1;
	}

	// constraint edge or edge of the hull
	static bool IsBlocked(const Face *f, int at)
	{
		return f->IsEdgeFixed(at) || !f->f[at]->IsDelaunay();
	}

	// positive if p is on the inner side of the edge opposite to v[at]
	static T Side(const Face *f, int at, const Vert &p)
	{
		const Vert *a = (const Vert *)f->v[NextOf(at)];
		const Vert *b = (const Vert *)f->v[PrevOf(at)];
		// vertices are clockwise
		return -predicates::adaptive::orient2d(a->x, a->y, b->x, b->y, p.x, p.y);
	}

	void ClearCavity(Cavity &cav)
	{
		for (size_t i = 0; i < cav.faces.size(); i++)
			cav.faces[i]->index = IDX_NONE;
		for (size_t i = 0; i < cav.excluded.size(); i++)
			cav.excluded[i]->index = IDX_NONE;
		cav.faces.clear();
		cav.excluded.clear();
	}

	// collects faces to be replaced when p is inserted into f, and the ordered rim around them
	// nothing is modified but face indices, returns false if p cannot be inserted
	bool FindCavity(Cavity &cav, Face *f, const Vert &p)
	{
		while (1)
		{
			for (size_t i = 0; i < cav.faces.size(); i++)
				cav.faces[i]->index = IDX_NONE;
			cav.faces.clear();

			f->index = IDX_CAVITY;
			cav.faces.push_back(f);

			Face *start = 0;
			int start_at = 0;

			for (size_t i = 0; i < cav.faces.size(); i++)
			{
				Face *c = cav.faces[i];
				for (int j = 0; j < 3; j++)
				{
					Face *n = (Face *)c->f[j];
					if (!IsBlocked(c, j))
					{
						if (n->index == IDX_CAVITY)
							continue;
						if (n->index != IDX_EXCLUDED && n->dotP(p))
						{
							n->index = IDX_CAVITY;
							cav.faces.push_back(n);
							continue;
						}
					}
					start = c;
					start_at = j;
				}
			}

			// go around the rim
			cav.rim.clear();
			const size_t expected = cav.faces.size() + 2;

			Face *c = start;
			int at = start_at;
			Face *offender = 0;
			do
			{
				RimEdge e;
				e.in = c;
				e.at = at;
				e.out = (Face *)c->f[at];
				e.a = (Vert *)c->v[NextOf(at)];
				e.b = (Vert *)c->v[PrevOf(at)];
				e.bits = c->GetEdgeBits(at);
				cav.rim.push_back(e);

				if (!offender && !(Side(c, at, p) > 0))
					offender = c;

				if (cav.rim.size() > 3 * cav.faces.size())
					return false;

				// next edge around b
				at = NextOf(at);
				while (!IsBlocked(c, at) && ((Face *)c->f[at])->index == IDX_CAVITY)
				{
					Face *n = (Face *)c->f[at];
					int back = 0;
					while (n->v[PrevOf(back)] != e.b || n->f[back] != c)
						back++;
					c = n;
					at = NextOf(back);
				}
			} while (c != start || at != start_at);

			if (!offender)
				return cav.rim.size() == expected;

			// p does not see all of the cavity, leave out the hidden face
			if (offender == f)
				return false;

			offender->index = IDX_EXCLUDED;
			cav.excluded.push_back(offender);
			for (size_t i = 0; i < cav.faces.size(); i++)
			{
				if (cav.faces[i] == offender)
				{
					cav.faces[i] = cav.faces.back();
					cav.faces.pop_back();
					break;
				}
			}
		}
	}

	// replaces cavity with faces around new vertex, there must be room for it
	void FillCavity(Cavity &cav, const Vert &p)
	{
		// may run out of memory, do it before anything is modified
		cav.fan.assign(cav.faces.begin(), cav.faces.end());
		cav.fan.push_back(face_alloc + (2 * (size_t)unique_points - 4));
		cav.fan.push_back(face_alloc + (2 * (size_t)unique_points - 3));

		Vert *v = vert_alloc + unique_points;
		v->x = p.x;
		v->y = p.y;
		v->i = inp_verts + added_points;
		v->next = first_internal_vert;
		first_internal_vert = v;
		vert_map[v->i] = unique_points;

		const uint8_t land = cav.faces[0]->flags & 0b01000000;

		unique_points++;
		added_points++;
		polygons += 2;
		out_verts += 6;

		const size_t num = cav.rim.size();
		for (size_t i = 0; i < num; i++)
		{
			const RimEdge &e = cav.rim[i];
			Face *n = cav.fan[i];

			size_t prev = i + num - 1;
			if (prev >= num)
				prev -= num;
			size_t next = i + 1;
			if (next == num)
				next = 0;

			n->v[0] = v;
			n->v[1] = e.a;
			n->v[2] = e.b;
			n->f[0] = e.out;
			n->f[1] = cav.fan[next];
			n->f[2] = cav.fan[prev];
			n->next = 0;
			n->index = IDX_NONE;
			n->flags = land;
			n->SetEdgeBits(0, e.bits);

			int back = 0;
			while (e.out->v[NextOf(back)] != e.b || e.out->v[PrevOf(back)] != e.a)
				back++;
			e.out->f[back] = n;

			e.a->sew = n;
		}
		v->sew = cav.fan[0];

		cav.faces.clear();
	}

	// private:
	// position of the edge of f opposite to v[at] in the face across it
	static int BackOf(const Face *f, int at)
	{
		const Face *g = (const Face *)f->f[at];
		int back = 0;
		while (g->f[back] != f || g->v[NextOf(back)] != f->v[PrevOf(at)])
			back++;
		return back;
	}

	// replaces the edge opposite to v[at] by the other diagonal, both faces together must be convex
	void FlipEdge(Face *f, int at)
	{
		Face *g = (Face *)f->f[at];
		const int back = BackOf(f, at);

		Vert *u = (Vert *)f->v[at];
		Vert *a = (Vert *)f->v[NextOf(at)];
		Vert *b = (Vert *)f->v[PrevOf(at)];
		Vert *w = (Vert *)g->v[back];

		Face *ua = (Face *)f->f[PrevOf(at)];
		Face *bu = (Face *)f->f[NextOf(at)];
		Face *aw = (Face *)g->f[NextOf(back)];
		Face *wb = (Face *)g->f[PrevOf(back)];

		const uint8_t ua_bits = f->GetEdgeBits(PrevOf(at));
		const uint8_t bu_bits = f->GetEdgeBits(NextOf(at));
		const uint8_t aw_bits = g->GetEdgeBits(NextOf(back));
		const uint8_t wb_bits = g->GetEdgeBits(PrevOf(back));

		// two of the outer edges move to the other face
		int i = 0;
		while (bu->v[NextOf(i)] != u || bu->v[PrevOf(i)] != b)
			i++;
		bu->f[i] = g;
		i = 0;
		while (aw->v[NextOf(i)] != w || aw->v[PrevOf(i)] != a)
			i++;
		aw->f[i] = f;

		f->v[0] = u;
		f->v[1] = a;
		f->v[2] = w;
		f->f[0] = aw;
		f->f[1] = g;
		f->f[2] = ua;
		f->SetEdgeBits(0, aw_bits);
		f->SetEdgeBits(1, 0);
		f->SetEdgeBits(2, ua_bits);

		g->v[0] = u;
		g->v[1] = w;
		g->v[2] = b;
		g->f[0] = wb;
		g->f[1] = bu;
		g->f[2] = f;
		g->SetEdgeBits(0, wb_bits);
		g->SetEdgeBits(1, bu_bits);
		g->SetEdgeBits(2, 0);

		u->sew = f;
		a->sew = f;
		w->sew = f;
		b->sew = g;
	}

	// adds a face to the list RestoreDelaunay() starts from
	static void QueueFace(Face **todo, Face *f)
	{
		if (f->index == IDX_QUEUED)
			return;
		f->index = IDX_QUEUED;
		f->next = *todo;
		*todo = f;
	}

	// flips edges of listed faces, and of faces changed by that, until all are Delaunay
	void RestoreDelaunay(Face *todo)
	{
		while (todo)
		{
			Face *f = todo;
			todo = (Face *)f->next;
			f->index = IDX_NONE;

			for (int i = 0; i < 3; i++)
			{
				if (IsBlocked(f, i))
					continue;

				Face *g = (Face *)f->f[i];
				if (f->dotP(*(Vert *)g->v[BackOf(f, i)]))
				{
					FlipEdge(f, i);
					QueueFace(&todo, f);
					QueueFace(&todo, g);
					break;
				}
			}
		}
	}

	// makes the edge of f opposite to v[at] an ordinary one
	void ReleaseEdge(Face *f, int at)
	{
		Face *g = (Face *)f->f[at];
		g->SetEdgeBits(BackOf(f, at), 0);
		f->SetEdgeBits(at, 0);

		Face *todo = 0;
		QueueFace(&todo, f);
		if (g->IsDelaunay())
			QueueFace(&todo, g);
		RestoreDelaunay(todo);
	}

	// remembers v if it is closer to p than all before, dist2 is squared distance of the closest one
	static void KeepClosest(const Vert &p, const Vert *v, T &dist2, const Vert *&closest)
	{
		const T dx = v->x - p.x;
		const T dy = v->y - p.y;
		const T d = dx * dx + dy * dy;
		if (d <= dist2)
		{
			dist2 = d;
			closest = v;
		}
	}

	// rounding moves points by a few digits
	static T GetReach(const Vert *a, const Vert *b, const Vert *c, const Vert *d)
	{
		const T ab = std::max(std::max(std::abs(a->x), std::abs(a->y)), std::max(std::abs(b->x), std::abs(b->y)));
		const T cd = std::max(std::max(std::abs(c->x), std::abs(c->y)), std::max(std::abs(d->x), std::abs(d->y)));
		return 16 * std::numeric_limits<T>::epsilon() * std::max(ab, cd);
	}

	// checks if v is on the edge a-b, but for <reach>
	static bool IsOnEdge(const Vert *v, const Vert *a, const Vert *b, T reach)
	{
		const T ax = a->x - v->x;
		const T ay = a->y - v->y;
		const T bx = b->x - v->x;
		const T by = b->y - v->y;
		if (!(ax * bx + ay * by < 0))
			return false;
		const T dx = b->x - a->x;
		const T dy = b->y - a->y;
		const T area2 = predicates::adaptive::orient2d(a->x, a->y, b->x, b->y, v->x, v->y);
		return std::abs(area2) <= reach * std::sqrt(dx * dx + dy * dy);
	}

	// finds a fixed edge of f with the opposite vertex on it, but for <reach>
	static int FindFlatSide(const Face *f, T reach)
	{
		for (int i = 0; i < 3; i++)
		{
			if (f->IsEdgeFixed(i) && IsOnEdge((const Vert *)f->v[i], (const Vert *)f->v[NextOf(i)], (const Vert *)f->v[PrevOf(i)], reach))
				return i;
		}
		return -1;
	}

	// leads the fixed edge of f opposite to v[at] through v[at], both parts are added to <fixed>
	void BendToApex(Face *f, int at, std::vector<std::pair<I, I>> &fixed)
	{
		const I a = (I)((const Vert *)f->v[NextOf(at)] - vert_alloc);
		const I b = (I)((const Vert *)f->v[PrevOf(at)] - vert_alloc);
		const I via = (I)((const Vert *)f->v[at] - vert_alloc);
		fixed.push_back(std::make_pair(a, via));
		fixed.push_back(std::make_pair(via, b));

		// an edge given twice has to stay even
		int times = 2;
		if (f->GetEdgeBits(at) & 0b00001000)
			times = 1;

		// both parts are the other sides of f
		for (int i = 0; i < times; i++)
		{
			((Face *)f->f[NextOf(at)])->ToggleEdgeFixed(BackOf(f, NextOf(at)));
			((Face *)f->f[PrevOf(at)])->ToggleEdgeFixed(BackOf(f, PrevOf(at)));
			f->ToggleEdgeFixed(NextOf(at));
			f->ToggleEdgeFixed(PrevOf(at));
		}
		ReleaseEdge(f, at);
	}

	// releases the fixed edge of f opposite to v[at], and adds its parts from both ends to <via> to <todo>
	void BendFixedEdge(Face *f, int at, I via, std::vector<std::pair<I, I>> &todo)
	{
		const I a = (I)((const Vert *)f->v[NextOf(at)] - vert_alloc);
		const I b = (I)((const Vert *)f->v[PrevOf(at)] - vert_alloc);

		int times = 2;
		if (f->GetEdgeBits(at) & 0b00001000)
			times = 1;
		for (int i = 0; i < times; i++)
		{
			todo.push_back(std::make_pair(a, via));
			todo.push_back(std::make_pair(via, b));
		}
		ReleaseEdge(f, at);
	}

	// leads <fixed> edges through vertices which form flat faces with them, stops after <max_bends>
	void BendToVertices(std::vector<std::pair<I, I>> &fixed, size_t &bends, size_t max_bends)
	{
		while (!fixed.empty())
		{
			const Vert *a = vert_alloc + fixed.back().first;
			const Vert *b = vert_alloc + fixed.back().second;
			fixed.pop_back();

			Face *side[2];
			int at[2];
			if (bends >= max_bends || !FindEdgeFaces(a, b, side, at) || !side[0]->IsEdgeFixed(at[0]))
				continue;

			for (int i = 0; i < 2; i++)
			{
				const Vert *v = (const Vert *)side[i]->v[at[i]];
				if (side[i]->IsDelaunay() && IsOnEdge(v, a, b, GetReach(a, b, v, v)))
				{
					bends++;
					BendToApex(side[i], at[i], fixed);
					break;
				}
			}
		}
	}

	// inserts p on the edge of f opposite to v[at], both halves stay fixed
	// if a vertex is found within <reach> of p, it is returned in <closest> and nothing is inserted
	bool SplitFixedEdge(Cavity &cav, Face *f, int at, const Vert &p, T reach, const Vert *&closest)
	{
		closest = 0;

		Face *g = (Face *)f->f[at];
		if (!g->IsDelaunay())
			return false;

		Vert *a = (Vert *)f->v[NextOf(at)];
		Vert *b = (Vert *)f->v[PrevOf(at)];
		const int back = BackOf(f, at);

		T dist2 = reach * reach;
		KeepClosest(p, a, dist2, closest);
		KeepClosest(p, b, dist2, closest);
		KeepClosest(p, (const Vert *)f->v[at], dist2, closest);
		KeepClosest(p, (const Vert *)g->v[back], dist2, closest);
		if (closest)
			return false;

		const uint8_t bits = f->GetEdgeBits(at);
		f->SetEdgeBits(at, 0);
		g->SetEdgeBits(back, 0);

		bool ok = false;
		try
		{
			// both faces have to go, which takes care of the edge between them
			// p may be on either side of it because of rounding
			ok = FindCavity(cav, f, p) && g->index == IDX_CAVITY;
			if (!ok)
			{
				ClearCavity(cav);
				ok = FindCavity(cav, g, p) && f->index == IDX_CAVITY;
			}

			if (ok)
			{
				for (size_t i = 0; i < cav.rim.size(); i++)
					KeepClosest(p, cav.rim[i].a, dist2, closest);
				ok = !closest;
			}

			if (ok)
				FillCavity(cav, p);
		}
		catch (std::bad_alloc &)
		{
			ClearCavity(cav);
			f->SetEdgeBits(at, bits);
			g->SetEdgeBits(back, bits);
			throw;
		}

		if (!ok)
		{
			ClearCavity(cav);
			f->SetEdgeBits(at, bits);
			g->SetEdgeBits(back, bits);
			return false;
		}

		for (size_t i = 0; i < cav.fan.size(); i++)
		{
			// v[1] of every fan face starts its rim edge, its edges 2 and 1 go to v[1] and v[2]
			if (cav.fan[i]->v[1] == a || cav.fan[i]->v[1] == b)
				cav.fan[i]->SetEdgeBits(2, bits);
			if (cav.fan[i]->v[2] == a || cav.fan[i]->v[2] == b)
				cav.fan[i]->SetEdgeBits(1, bits);
		}

		ClearCavity(cav);

		Face *todo = 0;
		for (size_t i = 0; i < cav.fan.size(); i++)
			QueueFace(&todo, cav.fan[i]);
		RestoreDelaunay(todo);
		return true;
	}

	virtual I ConstrainAndSplitEdges(I edges, const I *pa, const I *pb, size_t advance_bytes, I *unresolved, I max_points)
	{
		if (advance_bytes == 0)
			advance_bytes = 2 * sizeof(I);

		if (unresolved)
			*unresolved = 0;

		if (!first_dela_face)
			return 0;

		uint64_t time0 = uSec();

		if (errlog_proc)
			errlog_proc(errlog_file, "[...] constraining ");

		if (max_points < 0 || max_points > GetSpareIndices())
			max_points = GetSpareIndices();

		I added = 0;
		bool failed = false;
		int unfixed = 0;

		try
		{
			Cavity cav;
			// positions in vert_alloc, last one goes first
			// rest of an edge starts at its far end, a new vertex may have lots of faces around
			std::vector<std::pair<I, I>> todo;
			std::vector<std::pair<I, I>> fixed; // edges not checked for vertices beside them yet
			size_t max_bends = 16 * ((size_t)edges + (size_t)unique_points); // could go on forever
			size_t bends = 0;
			int percent = 0;

			for (I con = 0; con < edges && !failed; con++)
			{
				if (errlog_proc && (int)((double)con * 100 / edges) > percent)
				{
					percent = (int)((double)con * 100 / edges);
					errlog_proc(errlog_file, "\r[%2d%%] constraining ", percent);
				}

				const Vert *first = (const Vert *)GetVertexByIndex(*(const I *)((const char *)pa + (intptr_t)con * advance_bytes));
				const Vert *last = (const Vert *)GetVertexByIndex(*(const I *)((const char *)pb + (intptr_t)con * advance_bytes));
				if (!first || !last)
					continue;

				todo.push_back(std::make_pair((I)(first - vert_alloc), (I)(last - vert_alloc)));

				while (!todo.empty())
				{
					const std::pair<I, I> e = todo.back();
					todo.pop_back();
					if (e.first == e.second)
						continue;

					Vert *va = vert_alloc + e.first;
					Vert *vb = vert_alloc + e.second;

					Face **tail = 0;
					Vert *restart = 0;
					Face *f = FindConstraintOffenders(va, vb, &tail, &restart, true);
					while (f && !f->IsEdgeFixed(0))
						f = (Face *)f->next;

					if (!f)
					{
						if (restart)
						{
							// passes through a vertex
							todo.push_back(std::make_pair(e.second, (I)(restart - vert_alloc)));
							vb = restart;
						}
						ConstrainEdge(va, vb, unfixed);
						fixed.push_back(std::make_pair((I)(va - vert_alloc), (I)(vb - vert_alloc)));
						BendToVertices(fixed, bends, max_bends);
						continue;
					}

					// crosses a fixed edge
					const Vert *c = (const Vert *)f->v[1];
					const Vert *d = (const Vert *)f->v[2];

					// not only signs matter here, edges may cross at a tiny angle
					const T sc = std::abs(predicates::exact::orient2d(va->x, va->y, vb->x, vb->y, c->x, c->y));
					const T sd = std::abs(predicates::exact::orient2d(va->x, va->y, vb->x, vb->y, d->x, d->y));
					if (sd < sc)
						std::swap(c, d);
					const I ic = (I)(c - vert_alloc);
					const I id = (I)(d - vert_alloc);

					const T reach = GetReach(va, vb, c, d);

					// no point fits into a flat face, get rid of it
					Face *flat = f;
					int side = FindFlatSide(f, reach);
					if (side < 0 && f->f[0]->IsDelaunay())
					{
						flat = (Face *)f->f[0];
						side = FindFlatSide(flat, reach);
					}
					if (side >= 0 && bends < max_bends)
					{
						bends++;
						todo.push_back(e);
						BendToApex(flat, side, fixed);
						BendToVertices(fixed, bends, max_bends);
						continue;
					}

					// vertex both edges are led through
					const Vert *via = 0;
					if (IsOnEdge(c, va, vb, reach))
						via = c;
					else if (IsOnEdge(vb, c, d, reach))
						via = vb;
					else if (IsOnEdge(va, c, d, reach))
						via = va;

					if (!via && added < max_points)
					{
						if (2 * unique_points - 2 > max_faces || inp_verts + added_points >= max_verts)
						{
							const ptrdiff_t at = f - face_alloc;
							if (!GrowStorage(std::min((I)(max_points - added), (I)(unique_points / 8 + 16))))
							{
								failed = true;
								break;
							}
							f = face_alloc + at;
							c = vert_alloc + ic;
							d = vert_alloc + id;
						}

						const T t = std::min(sc, sd) / (sc + sd);
						Vert p;
						p.x = c->x + t * (d->x - c->x);
						p.y = c->y + t * (d->y - c->y);

						if (SplitFixedEdge(cav, f, 0, p, reach, via))
						{
							added++;
							max_bends += 16;
							todo.push_back(std::make_pair(e.second, (I)(unique_points - 1)));
							todo.push_back(std::make_pair(e.first, (I)(unique_points - 1)));
							continue;
						}
					}

					if (via && bends < max_bends)
					{
						bends++;
						const I at = (I)(via - vert_alloc);
						todo.push_back(std::make_pair(e.second, at));
						todo.push_back(std::make_pair(e.first, at));
						if (at != ic && at != id)
						{
							BendFixedEdge(f, 0, at, todo);
						}
						continue;
					}

					// breaks the fixed edge
					ReleaseEdge(f, 0);
					unfixed++;
					todo.push_back(e);
				}
			}
		}
		catch (std::bad_alloc &)
		{
			failed = true;
		}

		ListFaces();

		if (errlog_proc)
		{
			if (failed)
				errlog_proc(errlog_file, "\n[ERR] Not enough memory, shop for some more RAM. See you!\n");
			else
				errlog_proc(errlog_file, "\r[100] constraining (%lld ms)\n", (uSec() - time0) / 1000);
			if (unfixed)
				errlog_proc(errlog_file, "[WRN] %d crossing edges detected - unfixed\n", unfixed);
		}

		if (unresolved)
			*unresolved = (I)std::min((int64_t)unfixed, (int64_t)std::numeric_limits<I>::max());
		if (failed)
			return -1;
		return added;
	}

	// private:
	struct BadFace
	{
		T key;	// shortest edge squared
		T gap2; // squared distance its point has to keep from others
		I face; // position in face_alloc
		I v[3]; // positions of its vertices in vert_alloc
		size_t next;
	};

	// faces with shorter edges go first, those within a factor of 2 (of the squared length) in order of arrival
	struct BadQueue
	{
		enum
		{
			HALF = 1100 // covers all exponents of double, others share the first and the last list
		};
		static const size_t END = ~(size_t)0;

		std::vector<BadFace> pool;
		size_t head[2 * HALF + 1];
		size_t tail[2 * HALF + 1];
		size_t unused;
		int lowest;

		BadQueue() : unused(END), lowest(2 * HALF + 1)
		{
			for (int i = 0; i <= 2 * HALF; i++)
				head[i] = tail[i] = END;
		}

		void Push(const BadFace &b)
		{
			int slot = 0;
			if (b.key > 0)
			{
				int e = 0;
				std::frexp(b.key, &e);
				if (e > HALF)
					e = HALF;
				if (e < -HALF)
					e = -HALF;
				slot = e + HALF;
			}

			size_t at = unused;
			if (at == END)
			{
				at = pool.size();
				pool.push_back(b);
			}
			else
			{
				unused = pool[at].next;
				pool[at] = b;
			}
			pool[at].next = END;

			if (head[slot] == END)
				head[slot] = at;
			else
				pool[tail[slot]].next = at;
			tail[slot] = at;

			if (slot < lowest)
				lowest = slot;
		}

		bool Pop(BadFace *b)
		{
			while (lowest <= 2 * HALF && head[lowest] == END)
				lowest++;
			if (lowest > 2 * HALF)
				return false;

			const size_t at = head[lowest];
			*b = pool[at];
			head[lowest] = b->next;
			pool[at].next = unused;
			unused = at;
			return true;
		}
	};

	// private:
	// what is asked for by the caller of Refine()
	struct Limits
	{
		T max_area;
		T cos2_min;	  // squared cosine of the smallest angle allowed
		T cos2_lens;  // squared cosine of the apex angle at which a point is too close to a constraint edge
		T off_center; // distance of the off-center from the shortest edge, relative to its length
		T (*edge_len)(void *user, const typename IDelaBella2<T, I>::Vertex *v);
		void *user;
		std::vector<T> vert_area; // largest area wanted around a vertex, 0 = any, negative = not known yet
	};

	static void SetAngle(Limits &lim, T min_angle)
	{
		lim.cos2_min = 1;
		lim.cos2_lens = 1;
		lim.off_center = 0;

		if (!(min_angle > 0))
			return;

		// cannot be met long before that
		if (min_angle > 45)
			min_angle = 45;

		const T deg = T(3.14159265358979323846) / 180;
		const T c = std::cos(min_angle * deg);
		lim.cos2_min = c * c;

		// a wider lens would keep all points away from long edges
		const T cl = std::cos(2 * std::min(min_angle, T(30)) * deg);
		lim.cos2_lens = cl * cl;

		// slightly inside of the place where the apex angle is min_angle, as in Triangle by J. R. Shewchuk
		lim.off_center = T(0.475) / std::tan(min_angle * deg / 2);
	}

	T GetVertArea(Limits &lim, const Vert *v) const
	{
		const size_t at = (size_t)(v - vert_alloc);
		if (at >= lim.vert_area.size())
			lim.vert_area.resize((size_t)max_verts, T(-1));

		if (lim.vert_area[at] < 0)
		{
			// sqrt(2) times the area of an equilateral triangle
			// most faces end up well below the limit, this makes their edges len long on average
			const T len = lim.edge_len(lim.user, v);
			T area = T(0.6123724356957945) * len * len;
			if (!(len > 0) || !(area <= std::numeric_limits<T>::max()))
				area = 0;
			lim.vert_area[at] = area;
		}
		return lim.vert_area[at];
	}

	bool IsTooLarge(Limits &lim, const Face *f, T area) const
	{
		if (lim.max_area > 0 && area > lim.max_area)
			return true;

		if (!lim.edge_len)
			return false;

		T sum = 0;
		int num = 0;
		for (int i = 0; i < 3; i++)
		{
			const T a = GetVertArea(lim, (const Vert *)f->v[i]);
			if (a > 0)
			{
				sum += a;
				num++;
			}
		}
		return num > 0 && area * num > sum;
	}

	// queues face if it is too large or has too small angle
	void TestFace(Limits &lim, BadQueue &queue, Face *f) const
	{
		if (!f->IsDelaunay() || !(f->flags & 0b01000000))
			return;

		// len[i] is squared length of the edge opposite to v[i]
		T ex[3], ey[3], len[3];
		for (int i = 0; i < 3; i++)
		{
			const int j = NextOf(i);
			const int k = NextOf(j);
			ex[i] = f->v[k]->x - f->v[j]->x;
			ey[i] = f->v[k]->y - f->v[j]->y;
			len[i] = ex[i] * ex[i] + ey[i] * ey[i];
		}

		int s = 0;
		if (len[1] < len[s])
			s = 1;
		if (len[2] < len[s])
			s = 2;

		const int j = NextOf(s);
		const int k = NextOf(j);

		// vertices are clockwise
		const T area = std::abs(ex[0] * ey[1] - ey[0] * ex[1]) / 2;
		bool bad = IsTooLarge(lim, f, area);

		// circumradius of a well shaped triangle is less than its edges
		T gap2 = len[s];
		if (bad)
			gap2 /= 3;

		if (!bad && lim.cos2_min < 1)
		{
			// smallest angle is opposite to the shortest edge
			const T dot = ex[j] * ex[k] + ey[j] * ey[k];
			bad = dot * dot > lim.cos2_min * len[j] * len[k];
		}

		// the shortest edge is almost lost in rounding, do not fill the place with points
		T reach = 0;
		for (int i = 0; i < 3; i++)
			reach = std::max(reach, std::max(std::abs(f->v[i]->x), std::abs(f->v[i]->y)));
		const T min_gap = 64 * std::numeric_limits<T>::epsilon() * reach;

		if (bad && gap2 > min_gap * min_gap)
		{
			BadFace q;
			q.key = len[s];
			q.gap2 = gap2;
			q.face = (I)(f - face_alloc);
			for (int i = 0; i < 3; i++)
				q.v[i] = (I)((const Vert *)f->v[i] - vert_alloc);
			queue.Push(q);
		}
	}

	// circumcenter, or the off-center if it is closer to the shortest edge
	static void PlacePoint(const Limits &lim, const Face *f, Vert &p)
	{
		int s = 0;
		T best = 0;
		for (int i = 0; i < 3; i++)
		{
			const T dx = f->v[PrevOf(i)]->x - f->v[NextOf(i)]->x;
			const T dy = f->v[PrevOf(i)]->y - f->v[NextOf(i)]->y;
			const T len = dx * dx + dy * dy;
			if (i == 0 || len < best)
			{
				best = len;
				s = i;
			}
		}

		const Vert *a = (const Vert *)f->v[NextOf(s)];
		const Vert *b = (const Vert *)f->v[PrevOf(s)];
		const Vert *c = (const Vert *)f->v[s];

		const T bx = b->x - a->x;
		const T by = b->y - a->y;
		const T cx = c->x - a->x;
		const T cy = c->y - a->y;
		const T bb = bx * bx + by * by;
		const T cc = cx * cx + cy * cy;

		const T den = 2 * predicates::adaptive::orient2d(a->x, a->y, b->x, b->y, c->x, c->y);

		T dx = (cy * bb - by * cc) / den;
		T dy = (bx * cc - cx * bb) / den;

		if (lim.off_center > 0)
		{
			// vertices are clockwise, c is on the right of a-b
			const T ox = bx / 2 + lim.off_center * by;
			const T oy = by / 2 - lim.off_center * bx;
			const T oo = ox * ox + oy * oy;
			if (oo <= std::numeric_limits<T>::max() && !(dx * dx + dy * dy <= oo))
			{
				dx = ox;
				dy = oy;
			}
		}

		p.x = a->x + dx;
		p.y = a->y + dy;
	}

	// walks straight from the center of f to p, returns 0 if there is a fixed edge on the way
	Face *WalkTo(Face *f, const Vert &p) const
	{
		Vert c;
		c.x = (f->v[0]->x + f->v[1]->x + f->v[2]->x) / 3;
		c.y = (f->v[0]->y + f->v[1]->y + f->v[2]->y) / 3;

		int from = -1;
		I steps = out_verts / 3;

		while (steps-- > 0)
		{
			// leave through the edge which is crossed by the line c-p
			int exit = -1;
			if (from < 0)
			{
				for (int i = 0; i < 3 && exit < 0; i++)
				{
					if (Side(f, i, p) < 0)
					{
						const Vert *a = (const Vert *)f->v[NextOf(i)];
						const Vert *b = (const Vert *)f->v[PrevOf(i)];
						const T sa = predicates::adaptive::orient2d(c.x, c.y, p.x, p.y, a->x, a->y);
						const T sb = predicates::adaptive::orient2d(c.x, c.y, p.x, p.y, b->x, b->y);
						if (sa >= 0 && sb <= 0)
							exit = i;
					}
				}
			}
			else
			{
				const Vert *v = (const Vert *)f->v[from];
				const T sv = predicates::adaptive::orient2d(c.x, c.y, p.x, p.y, v->x, v->y);

				// vertices are clockwise
				if (sv > 0)
					exit = PrevOf(from);
				else
					exit = NextOf(from);

				if (Side(f, exit, p) >= 0)
					exit = -1;
			}

			if (exit < 0)
			{
				for (int i = 0; i < 3; i++)
				{
					if (Side(f, i, p) < 0)
						return 0;
				}
				return f;
			}

			if (IsBlocked(f, exit))
				return 0;

			Face *g = (Face *)f->f[exit];
			from = 0;
			while (g->f[from] != f)
				from++;
			f = g;
		}

		return 0;
	}

	// checks spacing around p and distance from fixed edges
	bool IsPlaceable(const Limits &lim, const Cavity &cav, const Vert &p, T gap2) const
	{
		// allow for rounding of the point position
		gap2 *= T(0.999);

		for (size_t i = 0; i < cav.rim.size(); i++)
		{
			const RimEdge &e = cav.rim[i];
			const T ax = e.a->x - p.x;
			const T ay = e.a->y - p.y;
			const T aa = ax * ax + ay * ay;
			if (!(aa >= gap2))
				return false;

			if (IsBlocked(e.in, e.at))
			{
				const T bx = e.b->x - p.x;
				const T by = e.b->y - p.y;
				const T bb = bx * bx + by * by;
				const T dot = ax * bx + ay * by;
				if (dot < 0 && dot * dot >= lim.cos2_lens * aa * bb)
					return false;
			}
		}
		return true;
	}

	virtual I Refine(T min_angle, T max_area, T (*edge_len)(void *user, const typename IDelaBella2<T, I>::Vertex *v), void *user, I max_points)
	{
		if (!first_dela_face)
			return 0;

		bool few_indices = false;
		if (max_points < 0 || max_points > GetSpareIndices())
		{
			max_points = GetSpareIndices();
			few_indices = true;
		}

		uint64_t time0 = uSec();

		if (errlog_proc)
			errlog_proc(errlog_file, "[...] refining ");

		I added = 0;
		bool failed = false;
		try
		{
			Limits lim;
			SetAngle(lim, min_angle);
			lim.max_area = max_area;
			lim.edge_len = edge_len;
			lim.user = user;

			BadQueue queue;
			Cavity cav;

			I room = 0;
			const I faces = 2 * unique_points - 4;
			for (I i = 0; i < faces; i++)
				face_alloc[i].index = IDX_NONE;
			for (I i = 0; i < faces; i++)
				TestFace(lim, queue, face_alloc + i);

			while (1)
			{
				BadFace q;
				if (!queue.Pop(&q))
				{
					few_indices = false;
					break;
				}

				if (added >= max_points)
					break;

				if (!room)
				{
					room = max_points - added;
					if (room > unique_points / 2 + 64)
						room = unique_points / 2 + 64;
					if (!GrowStorage(room))
					{
						failed = true;
						break;
					}
				}

				// may be gone since it was queued
				Face *f = face_alloc + q.face;
				if (f->v[0] != vert_alloc + q.v[0] || f->v[1] != vert_alloc + q.v[1] || f->v[2] != vert_alloc + q.v[2])
					continue;

				Vert p;
				PlacePoint(lim, f, p);

				Face *at = WalkTo(f, p);
				bool fits = at != 0;
				if (fits)
				{
					fits = FindCavity(cav, at, p) && f->index == IDX_CAVITY && IsPlaceable(lim, cav, p, q.gap2);
				}

				if (!fits)
				{
					ClearCavity(cav);
					continue;
				}

				FillCavity(cav, p);
				room--;
				added++;
				if (errlog_proc && (long long)added % 100000 == 0)
					errlog_proc(errlog_file, "\r[...] refining, %lld points added ", (long long)added);

				for (size_t i = 0; i < cav.fan.size(); i++)
					TestFace(lim, queue, cav.fan[i]);
				ClearCavity(cav);
			}
		}
		catch (std::bad_alloc &)
		{
			failed = true;
		}
		catch (...)
		{
			// comes from edge_len
			ListFaces();
			throw;
		}

		ListFaces();

		if (errlog_proc)
		{
			if (failed)
				errlog_proc(errlog_file, "\n[ERR] Not enough memory, shop for some more RAM. See you!\n");
			else
				errlog_proc(errlog_file, "\r[100] refining (%lld ms)\n", (uSec() - time0) / 1000);
			if (few_indices && !failed)
				errlog_proc(errlog_file, "[WRN] index type too small for all points needed!\n");
		}

		if (failed)
			return -1;
		return added;
	}

	virtual I FloodFill(bool invert, const typename IDelaBella2<T, I>::Simplex **exterior, int depth)
	{
		if (!first_dela_face)
			return 0;

		uint64_t time0 = uSec();

		if (errlog_proc)
			errlog_proc(errlog_file, "[...] flood filling ");

		if (depth <= 0)
			depth = -1;

		const I marker = -1;
		const I seeded = -2;
		uint8_t fill = invert ? 0b01000000 : 0;

		// 0. seed list with boundary faces
		//    excluding ones with all their boundary edges marked as fixed odd times
		//    - iterate boundary verts, iterate faces around, check boundary and fixed edges

		Face *seed = 0;
		Face *flip = 0;
		Face* flip_tail = 0;

		Vert *v = first_boundary_vert;
		Vert *e = v;
		do
		{
			Iter it;
			Face *hull = (Face *)v->StartIterator(&it);
			Face *dela = (Face *)it.Next();

			while (hull->IsDelaunay())
			{
				hull = dela;
				dela = (Face *)it.Next();
			}

			while (!dela->IsDelaunay())
			{
				hull = dela;
				dela = (Face *)it.Next();
			}

			// ok we're on the boundary dela(around,around+1)

			static const int next[3] = {1, 2, 0};
			static const int inside[3] = {2, 0, 1};

			int odds = 0, bounds = 1;
			if (dela->flags & (0b1000 << inside[it.around]))
				odds++;

			if (!dela->f[it.around]->IsDelaunay())
			{
				if (dela->flags & (0b1000 << it.around))
					odds++;
				bounds++;
			}

			if (!dela->f[next[it.around]]->IsDelaunay())
			{
				if (dela->flags & (0b1000 << next[it.around]))
					odds++;
				bounds++;
			}

			if (odds < bounds)
			{
				// make sure we dont seed same dela twice
				if (dela->index != seeded)
				{
					dela->index = seeded;
					dela->next = seed;
					seed = dela;
				}
			}
			else
			{
				// make sure we dont seed same dela twice
				if (dela->index != seeded)
				{
					dela->index = seeded;
					dela->next = flip;
					flip = dela;
					if (!flip_tail)
						flip_tail = flip;
				}
			}

			v = (Vert *)v->next;
		} while (v != e);

		if (!seed)
		{
			// invert if boundary is fully
			// covered with odd-fixed edges
			seed = flip;
			flip = 0;
			fill ^= 0b01000000;
			flip_tail = 0;

			depth--;
		}

		int acc = 0;
		int pro = 0;
		int tot = (int)out_verts / 3;

		while (seed && depth)
		{
			Face *stack = seed;
			seed = 0;
			// 1. convert seed list to stack
			//    - for every face in list
			//      - overwrite interior/exterior flag with current fill
			//      - mark as proceed index = -1
			Face *f = stack;
			while (f)
			{
				f->flags = (f->flags & 0b00111111) | fill;
				f->index = marker;
				f = (Face *)f->next;
				acc++;

				if (acc >= pro)
				{
					uint64_t p = (int)((uint64_t)100 * acc / tot);
					pro = (int)((p + 1) * tot / 100);
					if (pro >= tot)
						pro = (int)tot - 1;
					if (acc == tot - 1)
					{
						p = 100;
					}
					if (errlog_proc)
						errlog_proc(errlog_file, "\r[%2d%s] flood filling ", p, p >= 100 ? "" : "%");
				}
			}

			if (flip)
			{
				flip_tail->next = seed;
				seed = flip;
				flip = 0;
				flip_tail = 0;
			}			

			// 2. until stack is not empty
			//    - pop 1 face from stack
			//    - check its every neighbor
			//      - if not processed yet (index != -1) and
			//      - if dela face (flag & 0x80 == 0) and
			//      - if shared edge is not odd-fixed then:
			//        - remove from seed list if it is there! (maybe its not frequent, so iterate seed stack)
			//        - push it to stack
			//        - overwrite interior/exterior flag with current fill
			//        - mark as processed index = -1
			//      else
			//        - push face to seed list (it must be possible to remove it, maybe it is not frequent so we can stack it)
			while (stack)
			{
				f = stack;
				stack = (Face *)f->next;

				for (int i = 0; i < 3; i++)
				{
					Face *n = (Face *)f->f[i];
					if (n->index != marker && n->IsDelaunay())
					{
						if ((f->flags & (0b1000 << i)) == 0)
						{
							if (n->index == seeded)
							{
								// can be slow - check / rethink
								// try reverse pushing !!!
								Face **p = &seed;
								Face *s = seed;
								while (s != n)
								{
									p = (Face **)&s->next;
									s = (Face *)s->next;
								}
								*p = (Face *)n->next;
							}

							n->next = stack;
							stack = n;

							n->flags = (n->flags & 0b00111111) | fill;
							n->index = marker;

							acc++;
							if (acc >= pro)
							{
								uint64_t p = (int)((uint64_t)100 * acc / tot);
								pro = (int)((p + 1) * tot / 100);
								if (pro >= tot)
									pro = (int)tot - 1;
								if (acc == tot - 1)
								{
									p = 100;
								}
								if (errlog_proc)
									errlog_proc(errlog_file, "\r[%2d%s] flood filling ", p, p >= 100 ? "" : "%");
							}
						}
						else if (n->index != seeded)
						{
							n->index = seeded;
							n->next = seed;
							seed = n;
						}
					}
				}
			}

			// 3. if seed list is not empty
			//    - flip current fill mode
			//    - jump to 1.

			depth--;
			fill ^= 0b01000000;
		}

		// 4. rebuild face list and assign indexes

		// - run through face_alloc make 3 lists:
		//   - interior
		//   - exterior
		//   - hull

		polygons = out_verts / 3;

		I faces = polygons + out_hull_faces;

		first_hull_face = 0;
		first_dela_face = 0;

		Face *last_interior_face = 0;
		Face *first_exterior_face = 0;

		I interior = 0;

		// index
		I dela = 0;
		I hull = 0;

		for (int i = 0; i < faces; i++)
		{
			Face *f = face_alloc + i;

			if (f->IsDelaunay())
			{

				if (f->index != marker)
				{
					f->flags = (f->flags & ~0b01000000) | fill;
				}

				if (f->flags & 0b01000000)
				{
					if (!interior)
					{
						last_interior_face = f;
						f->next = first_exterior_face;
					}
					else
						f->next = first_dela_face;

					interior++;
					first_dela_face = f;
				}
				else
				{
					f->next = first_exterior_face;
					first_exterior_face = f;
					if (interior)
						last_interior_face->next = f;
				}

				f->index = dela++;
			}
			else
			{
				f->next = first_hull_face;
				first_hull_face = f;
				f->index = hull++;
			}
		}

		if (!first_dela_face)
			first_dela_face = first_exterior_face;

		if (exterior)
			*exterior = first_exterior_face;

		if (errlog_proc)
			errlog_proc(errlog_file, "\r[100] flood filling (%lld ms)\n", (uSec() - time0) / 1000);

		return interior;
	}

	virtual I Polygonize(const typename IDelaBella2<T, I>::Simplex *poly[])
	{
		if (!first_dela_face)
			return 0;

		const I marker = (I)(-1);

		uint64_t time0 = uSec();
		Face **buf = 0;
		if (!poly)
		{
			buf = (Face **)malloc(sizeof(Face *) * (size_t)out_verts / 3);
			poly = (const typename IDelaBella2<T, I>::Simplex **)buf;
			if (!poly)
				return -1;
		}

		// clear poly indices;
		Face *f = first_dela_face;
		while (f)
		{
			f->index = marker;
			f = (Face *)f->next;
		}

		I num = 0;
		f = first_dela_face;
		int pro = 0;
		I faces = out_verts / 3;
		I i = 0;
		while (f)
		{
			if (i >= pro)
			{
				uint64_t p = (int)((uint64_t)100 * i / faces);
				pro = (int)((p + 1) * faces / 100);
				if (pro >= faces)
					pro = (int)faces - 1;
				if (i == faces - 1)
					p = 100;
				if (errlog_proc)
					errlog_proc(errlog_file, "\r[%2d%s] polygonizing ", p, p >= 100 ? "" : "%");
			}
			i++;

			bool new_poly = true;
			Face *next = (Face *)f->next;
			for (int i = 0; i < 3; i++)
			{
				// if (classify)
				{
					if (f->IsEdgeFixed(i))
						continue;
				}

				Face *a = (Face *)f->f[i];

				I index = a->index;

				if (index != marker && a->IsDelaunay())
				{
					int j = 0;
					for (; j < 3; j++)
					{
						Vert *v = (Vert *)a->v[j];
						if (v != f->v[0] && v != f->v[1] && v != f->v[2] && !f->dot0(*v))
							break;
					}

					if (j == 3)
					{
						I dest = f->index;
						if (dest != marker)
						{
							// merging polys !!!
							Face *m = (Face *)poly[index];
							while (m)
							{
								Face *n = (Face *)m->next;
								m->index = dest;
								m->next = (Face *)poly[dest];
								poly[dest] = m;
								m = n;
							}

							// fill the gap
							if (index < num - 1)
							{
								dest = index;
								index = num - 1;
								poly[dest] = 0;

								m = (Face *)poly[index];
								while (m)
								{
									Face *n = (Face *)m->next;
									m->index = dest;
									m->next = (Face *)poly[dest];
									poly[dest] = m;
									m = n;
								}
							}

							num--;
						}
						else
						{
							new_poly = false;
							// merge f with existing poly
							f->index = index;
							f->next = (Face *)poly[index];
							poly[index] = f;
						}
					}
				}
			}

			if (new_poly)
			{
				// start new poly
				f->next = 0;
				f->index = num;
				poly[num++] = f;
			}

			f = next;
		}

		polygons = num;

#if 1
		// ALTER POST PROC:
		// re-order triangles in every polygon and re-order indices in faces:
		// - first face defines first 3 verts in contour with v[0],v[1],v[2]
		// - every next face define just 1 additional vertex at its v[0]
		// thay can form fan or strip or arbitraty mix of both
		// without changing existing edges!

		for (I p = num - 1; p >= 0; p--)
		{
			Face *f = (Face *)(poly[p]);
			if (!f->next)
			{
				// single triangle
				// just link into list of polys
				if (p < num - 1)
					f->next = (Face *)poly[p + 1];
				continue;
			}

			Face *first = 0;
			// break list appart
			// so we can unmark all poly faces

			while (f)
			{
				Face *n = (Face *)f->next;

				if (!first)
				{
					// lookup good starting face (it will appear as last in the poly after all)
					// having exactly 2 poly boundary edges, exactly 1 inner edge

					int inner_edges =
						(f->f[0]->IsDelaunay() && f->f[0]->index == p) +
						(f->f[1]->IsDelaunay() && f->f[1]->index == p) +
						(f->f[2]->IsDelaunay() && f->f[2]->index == p);

					if (inner_edges == 1)
						first = f;
				}

				f->next = 0; // unmark
				f = n;
			}

#ifdef DELABELLA_AUTOTEST
			assert(first);
#endif

			Face *list = first; // here list is empty, first is used as sentinel

			f = first; // current face

			Face *last = 0; // will be one inserted right after first

			bool step_on = false; // is current vertex inserted

			Iter it;
			f->StartIterator(&it, (f->f[0]->IsDelaunay() && f->f[0]->index == p) ? 2 : (f->f[1]->IsDelaunay() && f->f[1]->index == p) ? 0
																				: 1);

			int dbg = 0;

			while (1)
			{
				if (!step_on && !f->next)
				{
					if (list == first)
						last = f;
					step_on = true;
					f->next = list;
					list = f;
					dbg++;

					// rotate such it.around becomes 0
					if (it.around != 0)
					{
						Face *fr = (Face *)f->f[0];
						Vert *vr = (Vert *)f->v[0];

						if (it.around == 1)
						{
							f->f[0] = f->f[1];
							f->f[1] = f->f[2];
							f->f[2] = fr;
							f->v[0] = f->v[1];
							f->v[1] = f->v[2];
							f->v[2] = vr;

							// if (classify)
							{
								f->RotateEdgeFlagsCW();
							}
						}
						else // it.around == 2
						{
							f->f[0] = f->f[2];
							f->f[2] = f->f[1];
							f->f[1] = fr;
							f->v[0] = f->v[2];
							f->v[2] = f->v[1];
							f->v[1] = vr;

							// if (classify)
							{
								f->RotateEdgeFlagsCCW();
							}
						}

						// adjust iterator after rot
						it.around = 0;
					}
				}

				static const int next_probe[] = {1, 2, 0};
				if (!f->f[next_probe[it.around]]->IsDelaunay() || f->f[next_probe[it.around]]->index != p)
				{
					// step on other leg:
					// and restart iterator
					static const int other_leg[3] = {2, 0, 1};
					f->StartIterator(&it, other_leg[it.around]);
					step_on = false;
					continue;
				}

				f = (Face *)it.Next();
				if (f == first)
					break;
			}

			// rotate list so first will be wrapped back to head of the face list
			first->next = list;
			list = first;

			// link last face with first face in next poly
			last->next = (p < num - 1) ? (Face *)poly[p + 1] : 0;

			// store ordered list in poly
			poly[p] = list;
		}

#else
		// merge polys into single list
		// they are separated by indexes
		for (int i = 0; i < num - 1; i++)
		{
			f = (Face *)poly[i];
			while (f->next)
				f = (Face *)f->next;
			f->next = (Face *)poly[i + 1];
		}
#endif

		first_dela_face = (Face *)poly[0];

		if (buf)
			free(buf);

		if (errlog_proc)
			errlog_proc(errlog_file, "\r[100] polygonizing (%lld ms)\n", (uSec() - time0) / 1000);

		return num;
	}

	virtual I Triangulate(I points, const T *x, const T *y, size_t advance_bytes, I stop)
	{
		uint64_t sort_stamp = uSec();

		// const size_t max_triangulate_indices = (size_t)points * 6 - 15;
		// const size_t max_voronoi_edge_indices = (size_t)points * 6 - 12;
		const size_t max_voronoi_poly_indices = (size_t)points * 7 - 9; // winner of shame!

		if (max_voronoi_poly_indices > (size_t)std::numeric_limits<I>::max())
		{
			if (errlog_proc)
				errlog_proc(errlog_file, "[ERR] index type too small for provided number of points!\n");
			return 0;
		}

		if (!x)
			return 0;

		if (!y)
			y = x + 1;

		if (advance_bytes < sizeof(T) * 2)
			advance_bytes = sizeof(T) * 2;

		if (!ReallocVerts(points))
			return 0;

		if (errlog_proc)
			errlog_proc(errlog_file, "[...] sorting vertices ");

		for (I i = 0; i < points; i++)
		{
			Vert* v = vert_alloc + i;
			v->i = i;
			v->x = *(const T*)((const char*)x + i * advance_bytes);
			v->y = *(const T*)((const char*)y + i * advance_bytes);
		}

		struct KD
		{
			const T xx, xy;
			const T yx, yy;

			I pro, acc, tot;
			int (* const errlog_proc)(void *file, const char *fmt, ...);
			void * const errlog_file;

			T bbox[4];

			T X(const Vert& v) const
			{
				return v.x * xx + v.y * xy;
			}

			T Y(const Vert& v) const
			{
				return v.x * yx + v.y * yy;
			}

			void Progress(I n)
			{
				acc += n;
				if (acc >= pro)
				{
					uint64_t p = (int)((uint64_t)100 * acc / tot);
					pro = (int)((p + 1) * tot / 100);
					if (pro >= tot)
						pro = (int)tot - 1;
					if (acc == tot - 1)
					{
						p = 100;
					}
					if (errlog_proc)
						errlog_proc(errlog_file, "\r[%2d%s] sorting vertices ", p, p >= 100 ? "" : "%");
				}
			}

			bool Split(Vert* v, I n)
			{
				const int limit = 256;

				struct Stk
				{
					struct
					{
						Vert* v;
						I n;
					} sub[limit];
					Stk* pop;
					Stk* push;
				};

				int depth = 1;
				Stk base = { {{v,n}}, 0,0 };
				Stk* stack = &base;

				while (1)
				{
					depth--;
					if (depth < 0)
					{
						stack = stack->pop;
						if (!stack)
							break;
						depth = limit - 1;
					}
					v = stack->sub[depth].v;
					n = stack->sub[depth].n;

					if (n < 2)
					{
						Progress(n);
						//return;
						continue;
					}

					bbox[0] = bbox[1] = X(v[0]);
					bbox[2] = bbox[3] = Y(v[0]);
					for (I i = 1; i < n; i++)
					{
						T x = X(v[i]);
						T y = Y(v[i]);
						bbox[0] = std::min(bbox[0], x);
						bbox[1] = std::max(bbox[1], x);
						bbox[2] = std::min(bbox[2], y);
						bbox[3] = std::max(bbox[3], y);
					}

					if (bbox[1] - bbox[0] >= bbox[3] - bbox[2] && bbox[0] < bbox[1])
					{
						T half = (bbox[1] + bbox[0]) / 2;
						if (half == bbox[0])
							half = bbox[1];

						struct
						{
							T X(const Vert& v) const
							{
								return v.x * xx + v.y * xy;
							}
							bool operator () (const Vert& a, const Vert& b) const
							{
								const T ax = X(a);
								const T bx = X(b);
								if (ax == bx)
								{
									if (a.x == b.x)
										return a.y < b.y;
									return a.x < b.x;
								}
								return ax < bx;
							}
							bool operator () (const Vert& v) const
							{
								return X(v) < t;
							}
							const T t;
							const T xx, xy;
						} p = { half, xx, xy };

						if (bbox[2] == bbox[3] || n == 2)
						{
							if (n>2)
								std::sort(v, v + n, p);
							Progress(n);

							#ifdef DELABELLA_AUTOTEST
							/*
							for (int i = 0; i < n; i++)
							{
								bool dup_allowed = true;
								for (int j = i+1; j < n; j++)
								{
									// all dups can occur only right after i
									bool diff = v[i].x != v[j].x || v[i].y != v[j].y;
									assert(dup_allowed || diff);
									if (dup_allowed && diff)
										dup_allowed = false;
								}
							}
							*/
							#endif
							//return;
							continue;
						}

						Vert* u = std::partition(v, v + n, p);
						if (u == v || u == v + n)
						{
							// only possible if coordinates are out of range, or values are not rounded when stored
							std::sort(v, v + n, p);
							Progress(n);
							continue;
						}

						#ifdef DELABELLA_AUTOTEST
						assert(u != v && u != v + n);
						/*
						for (int i = 0; i < (int)(u - v); i++)
						{
							for (int j = (int)(u - v); j < n; j++)
							{
								// all dups of i must be in the same partition!
								bool diff = v[i].x != v[j].x || v[i].y != v[j].y;
								assert(diff);
							}
						}
						for (int i = (int)(u - v); i < n; i++)
						{
							for (int j = 0; j < (int)(u - v); j++)
							{
								// all dups of i must be in the same partition!
								bool diff = v[i].x != v[j].x || v[i].y != v[j].y;
								assert(diff);
							}
						}
						*/
						#endif

						if (depth == limit)
						{
							depth = 0;
							if (!stack->push)
							{
								// oops
								stack->push = (Stk*)malloc(sizeof(Stk));
								if (!stack->push)
									break;
								stack->push->push = 0;
								stack->push->pop = stack;
							}
							stack = stack->push;
						}
					
						//Split(v, (I)(u - v));
						stack->sub[depth].v = v;
						stack->sub[depth].n = (I)(u - v);
						depth++;

						if (depth == limit)
						{
							depth = 0;
							if (!stack->push)
							{
								// oops
								stack->push = (Stk*)malloc(sizeof(Stk));
								if (!stack->push)
									break;
								stack->push->push = 0;
								stack->push->pop = stack;
							}
							stack = stack->push;
						}

						//Split(u, n - (I)(u - v));
						stack->sub[depth].v = u;
						stack->sub[depth].n = n - (I)(u - v);
						depth++;

						continue;
					}
					else
					if (bbox[2] < bbox[3])
					{
						T half = (bbox[3] + bbox[2]) / 2;
						if (half == bbox[2])
							half = bbox[3];

						struct
						{
							T Y(const Vert& v) const
							{
								return v.x * yx + v.y * yy;
							}
							bool operator () (const Vert& a, const Vert& b) const
							{
								const T ay = Y(a);
								const T by = Y(b);
								if (ay == by)
								{
									if (a.y == b.y)
										return a.x < b.x;
									return a.y < b.y;
								}
								return ay < by;
							}
							bool operator () (const Vert& v) const
							{
								return Y(v) < t;
							}
							const T t;
							const T yx, yy;
						} p = { half, yx, yy };

						if (bbox[0] == bbox[1] || n == 2)
						{
							if (n > 2)
								std::sort(v, v + n, p);
							Progress(n);

							#ifdef DELABELLA_AUTOTEST
							/*
							for (int i = 0; i < n; i++)
							{
								bool dup_allowed = true;
								for (int j = i+1; j < n; j++)
								{
									// all dups can occur only right after i
									bool diff = v[i].x != v[j].x || v[i].y != v[j].y;
									assert(dup_allowed || diff);
									if (dup_allowed && diff)
										dup_allowed = false;
								}
							}
							*/
							#endif

							//return;
							continue;
						}

						Vert* u = std::partition(v, v + n, p);
						if (u == v || u == v + n)
						{
							// only possible if coordinates are out of range, or values are not rounded when stored
							std::sort(v, v + n, p);
							Progress(n);
							continue;
						}

						#ifdef DELABELLA_AUTOTEST
						assert(u != v && u != v + n);
						/*
						for (int i = 0; i < (int)(u - v); i++)
						{
							for (int j = (int)(u - v); j < n; j++)
							{
								// all dups of i must be in the same partition!
								bool diff = v[i].x != v[j].x || v[i].y != v[j].y;
								if (!diff)
								{
									int a = 0;
								}
								assert(diff);
							}
						}
						for (int i = (int)(u - v); i < n; i++)
						{
							for (int j = 0; j < (int)(u - v); j++)
							{
								// all dups of i must be in the same partition!
								bool diff = v[i].x != v[j].x || v[i].y != v[j].y;
								assert(diff);
							}
						}
						*/
						#endif

						if (depth == limit)
						{
							depth = 0;
							if (!stack->push)
							{
								// oops
								stack->push = (Stk*)malloc(sizeof(Stk));
								if (!stack->push)
									break;
								stack->push->push = 0;
								stack->push->pop = stack;
							}
							stack = stack->push;
						}

						//Split(v, (I)(u - v));
						stack->sub[depth].v = v;
						stack->sub[depth].n = (I)(u - v);
						depth++;

						if (depth == limit)
						{
							depth = 0;
							if (!stack->push)
							{
								// oops
								stack->push = (Stk*)malloc(sizeof(Stk));
								if (!stack->push)
									break;
								stack->push->push = 0;
								stack->push->pop = stack;
							}
							stack = stack->push;
						}

						//Split(u, n - (I)(u - v));
						stack->sub[depth].v = u;
						stack->sub[depth].n = n - (I)(u - v);
						depth++;

						continue;
					}
					else
					{
						// all verts are dups
						// dont touch

						// ehm, actually they can appear as dups (inexact rot) 
						// but there may be a non dup hidden in the middle
						struct
						{
							bool operator () (const Vert& a, const Vert& b) const
							{
								if (a.x == b.x)
									return a.y < b.y;
								return a.x < b.x;
							}
						} p;

						if (n > 2)
							std::sort(v, v + n, p);
						Progress(n);

						#ifdef DELABELLA_AUTOTEST
						/*
						for (int i = 0; i < n; i++)
						{
							bool dup_allowed = true;
							for (int j = i+1; j < n; j++)
							{
								// all dups can occur only right after i
								bool diff = v[i].x != v[j].x || v[i].y != v[j].y;
								assert(dup_allowed || diff);
								if (dup_allowed && diff)
									dup_allowed = false;
							}
						}
						*/
						#endif
					}
				} // virtual stack while

				bool ret = stack == 0;

				stack = base.push;
				while (stack)
				{
					Stk* s = stack->push;
					free(stack);
					stack = s;
				}

				return ret;
			}
		};

		KD kd = { (T)2, (T)1, (T)-1, (T)2, 0,0,points, errlog_proc, errlog_file };

		// KD kd = { (T)1.1, (T)0.1, (T)-0.1, (T)1.1 }; // robustenss test
		if (!kd.Split(vert_alloc, points))
		{
			if (errlog_proc)
				errlog_proc(errlog_file, "\n[ERR] Not enough memory, shop for some more RAM. See you!\n");
			return 0;
		}

		#if 0
		exit(0);

		T xlo, xhi, ylo, yhi;
		xlo = xhi = *x;
		ylo = yhi = *y;

		for (I i = 0; i < points; i++)
		{
			Vert* v = vert_alloc + i;
			v->i = i;
			v->x = *(const T *)((const char *)x + i * advance_bytes);
			v->y = *(const T *)((const char *)y + i * advance_bytes);

			xlo = std::min(xlo,v->x);
			ylo = std::min(ylo,v->y);
			xhi = std::max(xhi,v->x);
			yhi = std::max(yhi,v->y);
		}

		// todo: scale up more robust!
		T xr = (xhi - xlo) / 2;
		T yr = (yhi - ylo) / 2;

		xlo -= xr;
		xhi += xr;
		ylo -= yr;
		yhi += yr;

		trans[0] = -xlo;
		trans[1] = -ylo;
		#endif


		out_hull_faces = 0;
		unique_points = 0;
		out_verts = Triangulate(&out_hull_faces, &sort_stamp, stop);
		polygons = out_verts / 3;
		return out_verts;
	}

	virtual void Destroy()
	{
		if (vert_map)
			free(vert_map);

		if (face_alloc)
		{
			// delete [] face_alloc;
			free(face_alloc);
		}

		if (vert_alloc)
		{
			// delete [] vert_alloc;
			free(vert_alloc);
		}

		delete this;
	}

	// num of points passed to last call to Triangulate()
	virtual I GetNumInputPoints() const
	{
		return inp_verts;
	}

	// num of verts returned from last call to Triangulate()
	virtual I GetNumOutputIndices() const
	{
		return out_verts;
	}

	virtual I GetNumOutputHullFaces() const
	{
		return out_hull_faces;
	}

	virtual I GetNumBoundaryVerts() const
	{
		return out_verts < 0 ? -out_verts : out_boundary_verts;
	}

	virtual I GetNumInternalVerts() const
	{
		return out_verts < 0 ? 0 : unique_points - out_boundary_verts;
	}

	// num of polygons
	virtual I GetNumPolygons() const
	{
		return polygons;
	}

	virtual const typename IDelaBella2<T, I>::Simplex *GetFirstDelaunaySimplex() const
	{
		return first_dela_face;
	}

	virtual const typename IDelaBella2<T, I>::Simplex *GetFirstHullSimplex() const
	{
		return first_hull_face;
	}

	virtual const typename IDelaBella2<T, I>::Vertex *GetFirstBoundaryVertex() const
	{
		return first_boundary_vert;
	}

	virtual const typename IDelaBella2<T, I>::Vertex *GetFirstInternalVertex() const
	{
		return first_internal_vert;
	}

	virtual const typename IDelaBella2<T, I>::Vertex *GetVertexByIndex(I i) const
	{
		if (i < 0 || i >= inp_verts + added_points)
			return 0;
		return vert_alloc + vert_map[i];
	}

	virtual void SetErrLog(int (*proc)(void *stream, const char *fmt, ...), void *stream)
	{
		errlog_proc = proc;
		errlog_file = stream;
	}

	virtual I GenVoronoiDiagramVerts(T *x, T *y, size_t advance_bytes) const
	{
		if (!first_dela_face)
			return 0;

		const I polys = polygons;
		const I contour = out_boundary_verts;
		I ret = polys + contour;

		if (!x || !y)
			return ret;

		if (advance_bytes < sizeof(T) * 2)
			advance_bytes = sizeof(T) * 2;

		const Face *f = first_dela_face;
		while (f)
		{
			const T v1x = f->v[1]->x - f->v[0]->x;
			const T v1y = f->v[1]->y - f->v[0]->y;
			const T v2x = f->v[2]->x - f->v[0]->x;
			const T v2y = f->v[2]->y - f->v[0]->y;

			const T v11 = v1x * v1x + v1y * v1y;
			const T v22 = v2x * v2x + v2y * v2y;
			const T v12 = (v1x * v2y - v1y * v2x) * 2;

			T cx = f->v[0]->x + (v2y * v11 - v1y * v22) / v12;
			T cy = f->v[0]->y + (v1x * v22 - v2x * v11) / v12;

			// yes, for polys < tris
			// we possibly calc it multiple times
			// and overwrite already calculated centers
			size_t offs = advance_bytes * (size_t)f->index;
			*(T *)((char *)x + offs) = cx;
			*(T *)((char *)y + offs) = cy;

			f = (Face *)f->next;
		}

		{
			size_t offs = advance_bytes * (size_t)polys;
			x = (T *)((char *)x + offs);
			y = (T *)((char *)y + offs);
		}

		Vert *prev = first_boundary_vert;
		Vert *vert = (Vert *)prev->next;
		for (I i = 0; i < contour; i++)
		{
			T nx = prev->y - vert->y;
			T ny = vert->x - prev->x;

			T nn = 1 / sqrt(nx * nx + ny * ny);
			nx *= nn;
			ny *= nn;

			size_t offs = advance_bytes * (size_t)i;
			*(T *)((char *)x + offs) = nx;
			*(T *)((char *)y + offs) = ny;

			prev = vert;
			vert = (Vert *)vert->next;
		}

		return ret;
	}

	virtual I GenVoronoiDiagramEdges(I *indices, size_t advance_bytes) const
	{
		if (!first_dela_face)
			return 0;

		const I polys = polygons;
		const I verts = unique_points;
		I ret = 2 * (verts + polys - 1);

		if (!indices)
			return ret;

		if (advance_bytes < sizeof(I))
			advance_bytes = sizeof(I);

		const I contour = out_boundary_verts;
		const I inter = verts - contour;

		I *idx = indices;

		Vert *vert = first_internal_vert;
		for (I i = 0; i < inter; i++)
		{
			Iter it;
			Face *t = (Face *)vert->StartIterator(&it);
			Face *e = t;

			I a = t->index; // begin
			do
			{
				I b = t->index;
				if (a < b)
				{
					*idx = a;
					idx = (I *)((char *)idx + advance_bytes);
					*idx = b;
					idx = (I *)((char *)idx + advance_bytes);
				}
				a = b;
				t = (Face *)it.Next();
			} while (t != e);

			// loop closing seg
			I b = t->index;
			if (a < b)
			{
				*idx = a;
				idx = (I *)((char *)idx + advance_bytes);
				*idx = b;
				idx = (I *)((char *)idx + advance_bytes);
			}
			a = b;

			vert = (Vert *)vert->next;
		}

		Vert *prev = first_boundary_vert;
		vert = (Vert *)prev->next;
		for (I i = 0; i < contour; i++)
		{
			I a = i + polys; // begin

			// iterate all dela faces around prev
			// add their voro-vert index == dela face index
			Iter it;
			Face *t = (Face *)prev->StartIterator(&it);

			// it starts at random face, so lookup the prev->vert edge
			while (1)
			{
				if (t->IsDelaunay())
				{
					if (t->v[0] == prev && t->v[1] == vert ||
						t->v[1] == prev && t->v[2] == vert ||
						t->v[2] == prev && t->v[0] == vert)
						break;
				}
				t = (Face *)it.Next();
			}

			// now iterate around, till we're inside the boundary
			while (t->IsDelaunay())
			{
				I b = t->index;

				if (a < b)
				{
					*idx = a;
					idx = (I *)((char *)idx + advance_bytes);
					*idx = b;
					idx = (I *)((char *)idx + advance_bytes);
				}
				a = b;

				t = (Face *)it.Next();
			}

			I b = (i == 0 ? contour - 1 : i - 1) + polys; // loop-wrapping!
			if (a < b)
			{
				*idx = a;
				idx = (I *)((char *)idx + advance_bytes);
				*idx = b;
				idx = (I *)((char *)idx + advance_bytes);
			}
			a = b;

			prev = vert;
			vert = (Vert *)vert->next;
		}

#ifdef DELABELLA_AUTOTEST
		assert(((char *)idx - (char *)indices) / advance_bytes == ret);
#endif

		return ret;
	}

	virtual I GenVoronoiDiagramPolys(I *indices, size_t advance_bytes, I *closed_indices) const
	{
		if (!first_dela_face)
			return 0;

		const I polys = polygons;
		const I contour = out_boundary_verts;
		const I verts = unique_points;
		I ret = 3 * verts + 2 * (polys - 1) + contour;

		if (!indices)
			return ret;

		if (advance_bytes < sizeof(I))
			advance_bytes = sizeof(I);

		const I inter = verts - contour;
		const I poly_ending = ~0;

		I *idx = indices;

		I closed = 0;
		Vert *vert = first_internal_vert;
		for (I i = 0; i < inter; i++)
		{
			Iter it;
			Face *t = (Face *)vert->StartIterator(&it);
			Face *e = t;

			// faces of one polygon follow each other
			Iter back = it;
			I last = back.Prev()->index;

			do
			{
				I a = t->index;
				if (a != last)
				{
					*idx = a;
					idx = (I *)((char *)idx + advance_bytes);
					closed++;
				}
				last = a;

				t = (Face *)it.Next();
			} while (t != e);

			// loop closing seg
			I a = poly_ending;
			*idx = a;
			idx = (I *)((char *)idx + advance_bytes);
			closed++;

			vert = (Vert *)vert->next;
		}

		if (closed_indices)
			*closed_indices = closed;

		Vert *prev = first_boundary_vert;
		vert = (Vert *)prev->next;
		for (I i = 0; i < contour; i++)
		{
			I a = i + polys; // begin
			*idx = a;
			idx = (I *)((char *)idx + advance_bytes);

			// iterate all dela faces around prev
			// add their voro-vert index == dela face index
			Iter it;
			Face *t = (Face *)prev->StartIterator(&it);

			// it starts at random face, so lookup the prev->vert edge
			while (1)
			{
				if (t->IsDelaunay())
				{
					if (t->v[0] == prev && t->v[1] == vert ||
						t->v[1] == prev && t->v[2] == vert ||
						t->v[2] == prev && t->v[0] == vert)
						break;
				}
				t = (Face *)it.Next();
			}

			// now iterate around, till we're inside the boundary
			I last = a;
			while (t->IsDelaunay())
			{
				I a = t->index;
				if (a != last)
				{
					*idx = a;
					idx = (I *)((char *)idx + advance_bytes);
				}
				last = a;

				t = (Face *)it.Next();
			}

			a = (i == 0 ? contour - 1 : i - 1) + polys; // loop-wrapping!
			*idx = a;
			idx = (I *)((char *)idx + advance_bytes);

			a = poly_ending;
			*idx = a;
			idx = (I *)((char *)idx + advance_bytes);

			prev = vert;
			vert = (Vert *)vert->next;
		}

#ifdef DELABELLA_AUTOTEST
		assert(((char *)idx - (char *)indices) / advance_bytes == ret);
#endif

		return ret;
	}

	// private:
	void CheckVert(Vert *v) const
	{
		I all_faces = out_hull_faces + out_verts / 3;

		assert(v - vert_alloc >= 0);
		assert(v - vert_alloc < unique_points);

		Face *f = (Face *)v->sew;
		assert(f);
		assert(f - face_alloc >= 0);
		assert(f - face_alloc < all_faces);

		int refs = 0;
		for (int i = 0; i < 3; i++)
		{
			if (f->v[i] == v)
				refs++;
		}

		assert(refs == 1);
	}

	void CheckFace(Face *f) const
	{
		I all_faces = out_hull_faces + out_verts / 3;

		assert(f - face_alloc >= 0);
		assert(f - face_alloc < all_faces);

		for (int i = 0; i < 3; i++)
		{
			assert(f->v[i]);
			assert((Vert *)f->v[i] - vert_alloc >= 0);
			assert((Vert *)f->v[i] - vert_alloc < unique_points);
		}

		assert(f->v[0] != f->v[1] && f->v[1] != f->v[2] && f->v[2] != f->v[0]);

		for (int i = 0; i < 3; i++)
		{
			assert(f->f[i]);
			assert((Face *)f->f[i] - face_alloc >= 0);
			assert((Face *)f->f[i] - face_alloc < all_faces);
		}

		assert(f->f[0] != f && f->f[1] != f && f->f[2] != f);

		// check back refs & edge flags
		Vert *fv[][2] =
		{
			{(Vert *)f->v[1], (Vert *)f->v[2]},
			{(Vert *)f->v[2], (Vert *)f->v[0]},
			{(Vert *)f->v[0], (Vert *)f->v[1]}
		};

		for (int i = 0; i < 3; i++)
		{

			uint8_t nf = f->GetEdgeBits(i);

			Face *h = (Face *)f->f[i];
			Vert *a = fv[i][0];
			Vert *b = fv[i][1];
			if (h->v[0] == b && h->v[1] == a)
			{
				assert(h->f[2] == f);
				assert(nf == h->GetEdgeBits(2));
			}	
			else 
			if (h->v[1] == b && h->v[2] == a)
			{
				assert(h->f[0] == f);
				assert(nf == h->GetEdgeBits(0));
			}
			else
			{
				assert(h->v[2] == b && h->v[0] == a);
				assert(h->f[1] == f);
				assert(nf == h->GetEdgeBits(1));
			}
		}
	}

	virtual void CheckTopology() const
	{
		assert(first_boundary_vert);
		if (unique_points > out_boundary_verts)
			assert(first_internal_vert);
		assert(first_internal_vert != first_boundary_vert);

		{
			int check = 0;
			Vert *v = first_boundary_vert;
			while (v)
			{
				CheckVert(v);
				check++;
				v = (Vert *)v->next;
				if (v == first_boundary_vert)
					break;
			}
			assert(check == out_boundary_verts);
		}

		{
			int check = 0;
			Vert *v = first_internal_vert;
			while (v)
			{
				CheckVert(v);
				check++;
				v = (Vert *)v->next;
			}
			assert(check == unique_points - out_boundary_verts);
		}

		assert(first_dela_face);
		assert(first_hull_face);
		assert(first_dela_face != first_hull_face);

		{
			int check = 0;
			Face *f = first_dela_face;
			while (f)
			{
				CheckFace(f);
				check++;
				f = (Face *)f->next;
			}
			assert(check == out_verts / 3);
		}

		{
			int check = 0;
			Face *f = first_hull_face;
			while (f)
			{
				CheckFace(f);
				check++;
				f = (Face *)f->next;
			}
			assert(check == out_hull_faces);
		}
	}

	virtual I GetNumAddedPoints() const
	{
		return added_points;
	}
};

template <typename T, typename I>
IDelaBella2<T, I> *IDelaBella2<T, I>::Create()
{
	IDelaBella2<T, I> *ret = 0;
	try
	{
		ret = new CDelaBella2<T, I>;
	}
	catch (...)
	{
		ret = 0;
	}
	return ret;
}

template <typename T, typename I>
const T CDelaBella2<T, I>::Face::iccerrboundA = ((T(10) + T(96) * std::exp2(-(T)std::numeric_limits<T>::digits)) * std::exp2(-(T)std::numeric_limits<T>::digits));

template <typename T, typename I>
const T CDelaBella2<T, I>::Vert::resulterrbound = (T(3) + T(8) * std::exp2(-(T)std::numeric_limits<T>::digits)) * std::exp2(-(T)std::numeric_limits<T>::digits);

// this should cover all malcontents
template IDelaBella2<float, int8_t> *IDelaBella2<float, int8_t>::Create();
template IDelaBella2<double, int8_t> *IDelaBella2<double, int8_t>::Create();
template IDelaBella2<long double, int8_t> *IDelaBella2<long double, int8_t>::Create();

template IDelaBella2<float, int16_t> *IDelaBella2<float, int16_t>::Create();
template IDelaBella2<double, int16_t> *IDelaBella2<double, int16_t>::Create();
template IDelaBella2<long double, int16_t> *IDelaBella2<long double, int16_t>::Create();

template IDelaBella2<float, int32_t> *IDelaBella2<float, int32_t>::Create();
template IDelaBella2<double, int32_t> *IDelaBella2<double, int32_t>::Create();
template IDelaBella2<long double, int32_t> *IDelaBella2<long double, int32_t>::Create();

template IDelaBella2<float, int64_t> *IDelaBella2<float, int64_t>::Create();
template IDelaBella2<double, int64_t> *IDelaBella2<double, int64_t>::Create();
template IDelaBella2<long double, int64_t> *IDelaBella2<long double, int64_t>::Create();

