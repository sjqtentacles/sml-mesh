# sml-mesh

[![CI](https://github.com/sjqtentacles/sml-mesh/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-mesh/actions/workflows/ci.yml)

An **indexed face-list** polygon mesh for Standard ML (vertices in an array,
faces as lists of vertex indices). Supports outward face normals, the Euler
characteristic, and one level of **linear Catmull–Clark** subdivision.

> This is **not** a half-edge data structure and does not maintain explicit
> edge/adjacency records — connectivity is derived from the face list on demand.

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

## Example

`make example` builds and runs [`examples/demo.sml`](examples/demo.sml), which
builds the built-in cube, reports its Euler characteristic and face normals,
then subdivides it once and reports the same (output is byte-identical under
MLton and Poly/ML):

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
```

## Types

```sml
type vertex = { x : real, y : real, z : real }
type face          (* opaque — query via facesOf / faceNormal *)
type mesh = { verts : vertex array, faces : face list }
```

## Known limitations

- **Subdivision is *linear* Catmull–Clark**: faces are split using exact edge
  midpoints and face centroids (shared midpoints are de-duplicated, so the mesh
  stays watertight and Euler-invariant). No vertex-smoothing/averaging mask is
  applied, so the surface is preserved rather than rounded. It is therefore not
  Loop subdivision (which is for triangle meshes).
- `faceNormal` computes the unit normal over all vertices of the face (Newell's
  method; the zero vector for a face with no area) and orients it outward relative to the mesh centroid — correct for closed convex meshes.
- Subdivision is one level at a time; apply repeatedly for deeper refinement.
- No mesh I/O (OBJ / STL import-export) — out of scope.
- Non-manifold or open meshes may produce incorrect Euler numbers or normals.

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
  mesh.sig     MESH signature
  mesh.sml     cube, euler, faceNormal, subdivide
  mesh.mlb
test/
  test.sml     geometry assertion suite
```

## License

MIT. See [LICENSE](LICENSE).
