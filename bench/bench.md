
# Benchmarked Libraries:

- **DLB** "Delabella" (this library)  
  https://github.com/msokalski/delabella

- **CDT** "CDT" (with `CDT_USE_BOOST` and `KdTreeBFS`)  
  https://github.com/artem-ogre/CDT

- **TRI** "Triangle" (patched for x64)  
  https://www.cs.cmu.edu/~quake/triangle.html

- **FAD** "Fade 2D" (single threaded)  
  https://www.geom.at/products/fade2d

- **DEL** "Delaunator"  
  https://github.com/abellgithub/delaunator-cpp

Measured times include:
- Vertices preprocessing if required (removing duplicates, sorting)
- Triangulation
- Postprocessing if required (removing super geometry)

Platform details:
- Windows 10 Pro 21H2
- CPU: AMD Ryzen 9 5950X 16-Core Processor 3.40 GHz
- RAM: Patriot 2.666 GHz 2x16GB
- MSVC Compiler

<table>
  <caption>Uniform</camption>
  <tbody>
    <tr>
      <td>
        <img alt="uni3" src="./uni3.svg" height="300">
      </td>
      <td>
        <img alt="uni" src="./uni.png" width="300">
      </td>
    </tr>
    <tr>
      <td colspan="2">
        <pre lang="cpp">
        std::random_device rd{};
        uint64_t seed = rd();
        std::mt19937_64 gen{seed};
        std::uniform_real_distribution&lt;double&gt; uni(-1.0, +1.0);
        for (int i = 0; i &lt; n; i++)
        {
          v[i].x = uni(gen);
          v[i].y = uni(gen);
        }
        </pre>
      </td>
    </tr>
  </tbody>
 </table>
  
<table>
  <caption>Standard</camption>
  <tbody>
    <tr>
      <td>
        <img alt="std1" src="./std1.svg" height="300">
      </td>
      <td>
        <img alt="std" src="./std.png" width="300">
      </td>
    </tr>
    <tr>
      <td colspan="2">
        <pre lang="cpp">
        std::random_device rd{};
        uint64_t seed = rd();
        std::mt19937_64 gen{seed};
        std::normal_distribution&lt;double&gt; std(0.0, 2.0);
        for (int i = 0; i &lt; n; i++)
        {
          v[i].x = std(gen);
          v[i].y = std(gen);
        }
        </pre>
      </td>
    </tr>
  </tbody>
</table>

<table>
  <caption>Gamma</camption>
  <tbody>
    <tr>
      <td>
        <img alt="gam1" src="./gam1.svg" height="300">
      </td>
      <td>
        <img alt="gam" src="./gam.png" width="300">
      </td>
    </tr>
    <tr>
      <td colspan="2">
        <pre lang="cpp">
        std::random_device rd{};
        uint64_t seed = rd();
        std::mt19937_64 gen{seed};
        std::gamma_distribution&lt;double&gt; gam(0.1, 2.0);
        for (int i = 0; i &lt; n; i++)
        {
          v[i].x = gam(gen);
          v[i].y = gam(gen);
        }
        </pre>
      </td>
    </tr>
  </tbody>
</table>

<table>
  <caption>Symmetry</camption>
  <tbody>
    <tr>
      <td>
        <img alt="sym3" src="./sym3.svg" height="300">
      </td>
      <td>
        <img alt="sym" src="./sym.png" width="300">
      </td>
    </tr>
    <tr>
      <td colspan="2">
        <pre lang="cpp">
        std::random_device rd{};
        uint64_t seed = rd();
        std::mt19937_64 gen{seed};
        std::gamma_distribution&lt;double&gt; gam(0.1, 2.0);
        for (int i = 0; i &lt; n/8; i++)
        {
          v[8*i+0].x = gam(gen);
          v[8*i+0].y = gam(gen);
          v[8*i+1].x = -v[8*i+0].x;
          v[8*i+1].y = v[8*i+0].y;
          v[8*i+2].x = v[8*i+0].x;
          v[8*i+2].y = -v[8*i+0].y          
          v[8*i+3].x = -v[8*i+0].x;
          v[8*i+3].y = -v[8*i+0].y;
          v[8*i+4].x = v[8*i+0].y;
          v[8*i+4].y = v[8*i+0].x;
          v[8*i+5].x = -v[8*i+0].y;
          v[8*i+5].y = v[8*i+0].x;
          v[8*i+6].x = v[8*i+0].y;
          v[8*i+6].y = -v[8*i+0].x;
          v[8*i+7].x = -v[8*i+0].y;
          v[8*i+7].y = -v[8*i+0].x;
        }
        </pre>
      </td>
    </tr>
  </tbody>
</table>

<table>
  <caption>Circle</camption>
  <tbody>
    <tr>
      <td>
        <img alt="cir3" src="./cir3.svg" height="300">
      </td>
      <td>
        <img alt="cir" src="./cir.png" width="300">
      </td>
    </tr>
    <tr>
      <td colspan="2">
        <pre lang="cpp">
        std::random_device rd{};
        uint64_t seed = rd();
        std::mt19937_64 gen{seed};
        std::normal_distribution&lt;double&gt; std(0.0, 2.0);
        for (int i = 0; i &lt; n; i++)
        {
          double x = std(gen);
          double y = std(gen);
          double l = sqrt(x * x + y * y);
          v[8*i+0].x = x / l;
          v[8*i+0].y = y / l;
        }
        </pre>
      </td>
    </tr>
  </tbody>
 </table>

<table>
  <caption>Barycentric</camption>
  <tbody>
    <tr>
      <td>
        <img alt="bar1" src="./bar1.svg" height="300">
      </td>
      <td>
        <img alt="bar" src="./bar.png" width="300">
      </td>
    </tr>
    <tr>
      <td colspan="2">
        <pre lang="cpp">
        std::random_device rd{};
        uint64_t seed = rd();
        std::mt19937_64 gen{seed};
        std::gamma_distribution&lt;double&gt; gam(0.1, 2.0);
        const double tri[3][2]=
        {
            {-1.0,0.0},
            {0.0,sqrt(3.0)},
            {+1.0,0.0}
        };
        for (int i = 0; i &lt; n; i++)
        {
          double baryc[3];
          baryc[0] = gam(gen);
          baryc[1] = gam(gen);
          baryc[2] = gam(gen);
          double l = baryc[0] + baryc[1] + baryc[2]; 
          baryc[0] /= l;
          baryc[1] /= l;
          baryc[2] /= l;
          v[i].x =
              tri[0][0] * baryc[0] +
              tri[1][0] * baryc[1] + 
              tri[2][0] * baryc[2];
          v[i].y =
              tri[0][1] * baryc[0] +
              tri[1][1] * baryc[1] + 
              tri[2][1] * baryc[2];
        }
        </pre>
      </td>
    </tr>
  </tbody>
 </table>

<table>
  <caption>Hexagons</camption>
  <tbody>
    <tr>
      <td>
        <img alt="hex2" src="./hex2.svg" height="300">
      </td>
      <td>
        <img alt="hex" src="./hex.png" width="300">
      </td>
    </tr>
    <tr>
      <td colspan="2">
        <pre lang="cpp">
        // please see delabella-sdl2.cpp 
        // for implementation details
        </pre>
      </td>
    </tr>
  </tbody>
 </table>

# Refinement

- **DLB** "Delabella"
- **TRI** "Triangle"

Both are asked for angles of at least 20 degrees, and not to split given edges. They insert about the same number of points in all tests.

Platform details, different from the tests above:
- macOS 27.0
- CPU: Apple M1 Ultra
- Apple clang 21, -O3

## Inside of an outline

A smooth outline with a hole is divided into edges, which are 4 times shorter at the hole. There are no other points in the input. Time includes everything from the outline to the finished mesh: triangulation, constraint edges, removing the outside, and refinement. Charts show it by the number of points in the mesh. All triangles meet the limits with both programs.

Source code is in [outline.cpp](./outline.cpp).

Charts have two lines for each program:

- **total**, solid: everything from the outline to the finished mesh
- **before refine**, dashed: the part of it needed for triangulation, constraint edges and removing the outside. The rest is spent on inserting points

The two tests start from different outlines, so times of one should not be compared with the other. For a mesh of 1M points the outline has 6K points if size is limited, and 520K if only angles are. There, triangles reach across the empty inside at first, and every inserted point replaces more of them.

In the first test triangles are also limited in size, to about the length of outer edges. Most points are inserted by refinement, nearly all of them in large meshes.

<table>
  <caption>Outline, limited angle and size</caption>
  <tbody>
    <tr>
      <td>
        <img alt="outline_size" src="./outline_size.svg" height="300">
      </td>
      <td>
        <img alt="outline_size points" src="./outline_size.png" width="300">
      </td>
    </tr>
  </tbody>
</table>

In the second test only angles are limited, so triangles grow with the distance from the outline. About half of the points are on the outline.

<table>
  <caption>Outline, limited angle</caption>
  <tbody>
    <tr>
      <td>
        <img alt="outline_angle" src="./outline_angle.svg" height="300">
      </td>
      <td>
        <img alt="outline_angle points" src="./outline_angle.png" width="300">
      </td>
    </tr>
  </tbody>
</table>

## Random points

Time of refinement alone, by the number of points in the input. About half as many are inserted. All points are in one convex hull without constraint edges. Edges of the hull are not split, so smaller angles stay near it, about as many with both programs: 4% of triangles for 1K points, 0.4% for 100K.

<table>
  <caption>Uniform</caption>
  <tbody>
    <tr>
      <td>
        <img alt="refine" src="./refine.svg" height="300">
      </td>
      <td>
        <img alt="refine points" src="./refine.png" width="300">
      </td>
    </tr>
  </tbody>
</table>

<!--
| Results | Example preview |
| ------- | --------------- |
| ![uni3](./uni3.svg) | <img alt="uni" src="./uni.png" width="200" height="200"> |
| ![std1](./std1.svg) | <img alt="std" src="./std.png" width="200" height="200"> |
| ![gam1](./gam1.svg) | <img alt="std" src="./gam.png" width="200" height="200"> |
| ![sym3](./sym3.svg) | <img alt="sym" src="./sym.png" width="200" height="200"> |
| ![cir3](./cir3.svg) | <img alt="cir" src="./cir.png" width="200" height="200"> |
| ![hex2](./hex2.svg) | <img alt="hex" src="./hex.png" width="200" height="200"> |
| ![bar1](./bar1.svg) | <img alt="bar" src="./bar.png" width="200" height="200"> |
-->
