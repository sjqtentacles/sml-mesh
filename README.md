# sml-mesh

[![CI](https://github.com/sjqtentacles/sml-mesh/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-mesh/actions/workflows/ci.yml)

An **indexed face-list** polygon mesh for Standard ML (vertices in an array,
faces as lists of vertex indices). Supports outward face normals, the Euler
characteristic, and one level of **linear Catmull–Clark** subdivision; and, on
top of those, checked construction from face lists, primitives, topology
queries (edges, boundary loops, components, genus, orientation), areas and
volumes, editing (merge, weld, triangulate), true **Catmull–Clark**
subdivision with boundary rules, and a separate **half-edge** adjacency
structure.

> `Mesh` itself is **not** a half-edge data structure and keeps no edge or
> adjacency records — connectivity is derived from the face list on demand, in
> linear time. `HalfEdge.fromMesh` builds stored adjacency when you need it.

## API sketch

```sml
(* Built-in cube mesh *)
val m : Mesh.mesh = Mesh.cube ()

(* Euler characteristic V - E + F = 2 for a sphere-topology mesh *)
val e = Mesh.euler m    (* 2 for a closed convex mesh *)

(* Face normals *)
val faces = Mesh.facesOf m
val n : Mesh.vertex = Mesh.faceNormal m (List.hd faces)
(* n = {x, y, z} unit normal *)

(* Linear Catmull-Clark subdivision (one level): each n-gon -> n quads *)
val finer : Mesh.mesh = Mesh.subdivide m
(* cube: 6 faces -> 24, 8 verts -> 26, Euler still 2 *)
```

### Building and inspecting meshes

```sml
exception Mesh of string     (* raised by everything below on bad input *)

val fromFaces    : vertex list * int list list -> mesh   (* checked *)
val makeFace     : int list -> face        (* for hand-built records *)
val faceVertices : face -> int list
val faceDegree   : face -> int
val check        : mesh -> unit            (* raises Mesh naming the bad face *)
val numVerts     : mesh -> int
val numFaces     : mesh -> int
```

A mesh is well formed when every face has at least 3 indices, all in range and
none repeated within the face. `cube`, `euler`, `facesOf`, `faceNormal` and
`subdivide` behave exactly as before and never raise `Mesh`. Every other
function that takes a mesh checks it first, except `numVerts`, `numFaces`,
`centroid` and `bbox`, which do not look at the indices in the faces, and
`faceCentroid`, `faceArea` and `windingNormal`, which check only the face they
are given.

### Primitives

```sml
val tetrahedron  : unit -> mesh     (* V 4,  E 6,  F 4  *)
val octahedron   : unit -> mesh     (* V 6,  E 12, F 8  *)
val icosahedron  : unit -> mesh     (* V 12, E 30, F 20 *)
val dodecahedron : unit -> mesh     (* V 20, E 30, F 12 *)
val grid  : int * int -> mesh       (* open nx by ny plane of unit quads, z = 0 *)
val torus : { major : int, minor : int, R : real, r : real } -> mesh
```

All closed primitives, the cube included, are wound counter-clockwise seen
from outside.

### Topology

```sml
val edges          : mesh -> (int * int) list          (* (low, high), sorted *)
val numEdges       : mesh -> int
val eulerCharacteristic : mesh -> int                  (* euler in linear time *)
val edgeFaceCounts : mesh -> ((int * int) * int) list
val isClosed       : mesh -> bool    (* every edge on two faces *)
val isManifold     : mesh -> bool    (* edges on 1 or 2 faces, one fan per vertex *)
val isOriented     : mesh -> bool    (* neighbouring faces agree in winding *)
val boundaryLoops  : mesh -> int list list
val components     : mesh -> int
val genus          : mesh -> int option   (* closed orientable manifolds only *)
val flip           : mesh -> mesh         (* reverse every face *)
val orient         : mesh -> mesh option  (* NONE for e.g. a Mobius band *)
```

### Geometry

```sml
val faceCentroid   : mesh -> face -> vertex
val faceArea       : mesh -> face -> real      (* planar faces, convex or not *)
val windingNormal  : mesh -> face -> vertex    (* right-hand rule, never flipped *)
val area           : mesh -> real
val signedVolume   : mesh -> real              (* negative when wound inward *)
val centroid       : mesh -> vertex            (* mean of the vertices *)
val volumeCentroid : mesh -> vertex option     (* centre of mass of the solid *)
val bbox           : mesh -> { min : vertex, max : vertex } option
val vertexNormals  : mesh -> vertex array      (* area-weighted *)
```

`faceNormal` orients its result away from the vertex mean, which is only right
for convex meshes; `windingNormal` follows the face's own winding and is right
for any consistently wound mesh.

### Editing

```sml
val mapVerts    : (vertex -> vertex) -> mesh -> mesh
val translate   : vertex -> mesh -> mesh
val scale       : vertex -> mesh -> mesh       (* per-axis factors *)
val merge       : mesh * mesh -> mesh
val compact     : mesh -> mesh                 (* drop unused vertices *)
val weld        : real -> mesh -> mesh         (* merge vertices within a tolerance *)
val triangulate : mesh -> mesh                 (* fan; for convex faces *)
val triangles   : mesh -> (int * int * int) list
```

`weld tol` walks up the vertex indices; a vertex within `tol` (inclusive) of an
earlier kept vertex is replaced by the lowest-numbered such vertex, so the
result does not depend on anything but the input order. Faces that collapse
are dropped.

### Subdivision

```sml
val subdivideN    : int -> mesh -> mesh   (* subdivide n times, linear time per level *)
val catmullClark  : mesh -> mesh          (* true Catmull-Clark, with boundary rules *)
val catmullClarkN : int -> mesh -> mesh
```

`subdivideN n` returns exactly what `n` calls of `subdivide` return (same
numbering, same coordinates). `catmullClark` has the same connectivity and
numbering — old vertices, then one point per edge, then one per face — but
moves the points by the Catmull–Clark rules; on an open mesh a boundary edge
point is the midpoint and a boundary vertex becomes `(a + 6P + b) / 8`.

### Half-edge adjacency

`structure HalfEdge` (in `halfedge.sig` / `halfedge.sml`) stores twin, face and
vertex links in int arrays for an oriented manifold mesh:

```sml
val fromMesh : Mesh.mesh -> t        (* raises Mesh.Mesh if not an oriented manifold *)
val toMesh   : t -> Mesh.mesh
val numVerts : t -> int              (* also numFaces, numEdges, numHalfEdges *)
val next     : t -> int -> int       (* also prev *)
val twin     : t -> int -> int option            (* NONE on the boundary *)
val origin   : t -> int -> int       (* also dest, faceOf *)
val edgeFaces    : t -> int -> int * int option
val faceHalfEdge : t -> int -> int   (* also faceDegree, position *)
val outgoing     : t -> int -> int list          (* half-edges leaving a vertex *)
val vertexRing   : t -> int -> int list          (* neighbours, counter-clockwise *)
val vertexFaces  : t -> int -> int list
val valence      : t -> int -> int
val isBoundary   : t -> int -> bool  (* also isBoundaryVertex, vertexHalfEdge *)
```

Half-edges are numbered face by face: the `i`-th half-edge of face `f` is
`faceHalfEdge f + i` and runs from the face's `i`-th vertex to the next.

## Example

`make example` builds and runs [`examples/demo.sml`](examples/demo.sml), which
builds the built-in cube, reports its Euler characteristic and face normals,
subdivides it once and reports the same, then builds a pyramid from faces,
tabulates the primitives, and shows the topology queries, Catmull–Clark and
the half-edge structure (output is byte-identical under MLton and Poly/ML):

```
sml-mesh demo
=============

cube: 8 verts, 6 faces
  euler = 2
  faceNormal (face 0) = {x=0.000, y=0.000, z=~1.000}
  faceNormal (face 1) = {x=0.000, y=0.000, z=1.000}

subdivide: 26 verts, 24 faces
  euler = 2
  faceNormal (face 0) = {x=0.000, y=0.000, z=~1.000}

pyramid: 5 verts, 8 edges, 5 faces
  face degrees = [4,3,3,3,3]
  closed true, manifold true, oriented true
  area = 16.6491, volume = 4.0000
  centre of mass = {x=1.000, y=1.000, z=0.750}
  a bad face is refused: face 0: vertex index 1 out of range

primitive        V   E   F  genus     area   volume
tetrahedron      4   6   4      0   13.856    2.667
cube             8  12   6      0   24.000    8.000
octahedron       6  12   8      0    6.928    1.333
dodecahedron    20  30  12      0   31.544   14.472
icosahedron     12  30  20      0   34.641   17.454
grid 3x2        12  17   6      -    6.000    0.000
torus 8x6       48  96  48      1   35.353    7.348

grid 3x2 boundary loop = [0,1,2,3,7,11,10,9,8,4]
two cubes side by side: 16 verts, 2 components
  after weld: 12 verts, 1 component, manifold false
flipped cube volume = ~8.0

Catmull-Clark on the cube
level      V      F   volume  half-width
    0      8      6   8.0000      1.0000
    1     26     24   3.3333      1.0000
    2     98     96   2.8009      0.8785
    3    386    384   2.6646      0.8492
    4   1538   1536   2.6314      0.8419
corner (1,1,1) moves to {x=0.556, y=0.556, z=0.556}
linear split, 6 levels: 24578 verts, 24576 faces, volume 8.0

half-edges of a 2x2 grid: 16, edges 12
  vertex 0: ring [1,3], faces [0], boundary
  vertex 1: ring [2,4,0], faces [1,0], boundary
  vertex 4: ring [3,1,5,7], faces [0,1,3,2], interior
  twin of half-edge 1 = 7, twin of half-edge 0 = none
  a Mobius band is refused: HalfEdge: faces 0 and 2 disagree in winding on edge 0-1
```

## Types

```sml
type vertex = { x : real, y : real, z : real }
type face          (* abstract — makeFace / fromFaces in, faceVertices out *)
type mesh = { verts : vertex array, faces : face list }
```

## Known limitations

- **`subdivide` is *linear* Catmull–Clark**: faces are split using exact edge
  midpoints and face centroids (shared midpoints are de-duplicated, so the mesh
  stays watertight and Euler-invariant). No vertex-smoothing/averaging mask is
  applied, so the surface is preserved rather than rounded. It is therefore not
  Loop subdivision (which is for triangle meshes). For the smoothing rules use
  `catmullClark`; there are no creases, and an edge on more than two faces is
  rejected.
- `subdivide` and `euler` rescan lists and take time quadratic in the number of
  edges; they are kept as they were. `subdivideN` and `eulerCharacteristic`
  give the same results in linear time.
- `faceNormal` computes the unit normal over all vertices of the face (Newell's
  method; the zero vector for a face with no area) and orients it outward relative to the mesh centroid — correct for closed convex meshes.
- `subdivide` is one level at a time; `subdivideN` and `catmullClarkN` take a
  level count. Each level roughly quadruples the mesh.
- No mesh I/O (OBJ / STL import-export) — out of scope.
- V − E + F is well defined for open and non-manifold meshes too (a disc gives
  1), but `faceNormal`'s outward flip is only meaningful for closed convex
  meshes; use `windingNormal` elsewhere.
- `cube`, `euler`, `facesOf`, `faceNormal` and `subdivide` do not validate: on
  a hand-built record whose faces do not fit its vertex array they raise
  `Subscript`. Call `check` first, or build with `fromFaces`.
- `triangulate` fans from each face's first vertex, which is only a valid
  triangulation for convex faces. `faceArea` and `signedVolume` are right for
  planar concave faces as well.
- `orient` makes neighbouring faces agree but does not decide which side is
  outside; check the sign of `signedVolume` and `flip` if needed.
- `torus` uses `Math.sin`/`Math.cos`, so its coordinates can differ in the last
  bit between compilers or platforms; everything else uses only `+ - * /` and
  `Math.sqrt`.
- `faceArea`, `area`, `windingNormal` and `vertexNormals` square an area on the
  way, so they are meant for edge lengths between about 1e-75 and 1e75. Far
  outside that the area comes out infinite or 0 and the normal is the zero
  vector.
- `weld` never welds a vertex with a NaN or infinite coordinate.
- `grid`, `torus`, `subdivideN` and `catmullClarkN` raise `Mesh` when the result
  would have more than 2^30 - 1 vertices (for the last two: face corners). Below
  that they take time and memory in proportion to the result, and a size that
  does not fit in memory is not caught.
- `HalfEdge` accepts only consistently wound manifold meshes (with or without
  boundary); it is a read-only view, not an editing structure.

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-mesh
smlpkg sync
```

Reference from your `.mlb`:

```
lib/github.com/sjqtentacles/sml-mesh/mesh.mlb
```

## Building and testing

```sh
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make clean
```

## Project layout

```
sml.pkg
Makefile
lib/github.com/sjqtentacles/sml-mesh/
  mesh.sig      MESH signature
  mesh.sml      Mesh: construction, primitives, topology, geometry, editing, subdivision
  halfedge.sig  HALF_EDGE signature
  halfedge.sml  HalfEdge: twin / next / vertex-ring adjacency over a Mesh.mesh
  mesh.mlb      lists the four files above, in that order
test/
  test.sml           the original assertion suite; runs the files below
  fixtures.sml       shared test meshes (Mobius band, Klein bottle, L prism, ...)
  test_build.sml     construction, cube and subdivide in detail, primitives, subdivideN
  test_topo.sml      edges, manifoldness, orientation, boundary loops, genus
  test_geom.sml      areas, volumes, normals, editing, weld, Catmull-Clark
  test_halfedge.sml  the HalfEdge structure
  test_scale.sml     every added function on 100,000-element inputs
```

## License

MIT. See [LICENSE](LICENSE).
