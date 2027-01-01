(* test_geom.sml - areas, volumes, normals, editing, Catmull-Clark. *)
structure TestGeom =
struct
  open Harness
  structure M = Mesh
  open Fx

  fun run () =
  let
    val c = M.cube ()
    val l = lPrism ()
    val lf = M.facesOf l
    val tol = 1E~12
    fun vtuple ({ x, y, z } : M.vertex) = (x, y, z)

    val () = section "the comparison helper itself"
    val () = check "sameMesh sees the sign of zero and the last bit"
      (let fun at x = M.fromFaces ([ v3 (0.0, x, 0.0) ], [])
       in sameMesh (at 0.0, at 0.0) andalso not (sameMesh (at 0.0, at ~0.0))
          andalso not (sameMesh (at 1.0, at (1.0 + pow2 ~52))) andalso sameMesh (at (0.0 / 0.0), at (0.0 / 0.0))
       end)

    val () = section "face centroid, area, winding normal"
    val () = check "cube face 4 centroid" (vnear tol (M.faceCentroid c (List.nth (M.facesOf c, 4)), (1.0,0.0,0.0)))
    val () = check "L cap centroid is the corner mean" (vnear tol (M.faceCentroid l (hd lf), (4.0/3.0, 4.0/3.0, 0.0)))
    val () = checkReal "cube face area" (4.0, M.faceArea c (hd (M.facesOf c)))
    val () = checkReal "concave L cap area" (5.0, M.faceArea l (hd lf))
    val () = checkReal "L side area" (2.0, M.faceArea l (List.nth (lf, 4)))
    val () = checkReal "regular pentagon area"
      (let val a = 2.0 / ((1.0 + Math.sqrt 5.0) / 2.0) in a * a * Math.sqrt (25.0 + 10.0 * Math.sqrt 5.0) / 4.0 end,
       let val d = M.dodecahedron () in M.faceArea d (hd (M.facesOf d)) end)
    val () = check "cube winding normals"
      (ListPair.allEq (fn (f, e) => vnear tol (M.windingNormal c f, e))
         (M.facesOf c, [ (0.0,0.0,~1.0), (0.0,0.0,1.0), (0.0,~1.0,0.0), (0.0,1.0,0.0), (1.0,0.0,0.0), (~1.0,0.0,0.0) ]))
    val () = check "reversed cube: winding normals point in"
      (vnear tol (M.windingNormal (M.flip c) (hd (M.facesOf (M.flip c))), (0.0,0.0,1.0)))
    val () = check "no winding normal component is a negative zero"
      (allFaces c (fn f => let val { x, y, z } = M.windingNormal c f
                               fun ok v = not (Real.== (v, 0.0) andalso Real.signBit v)
                           in ok x andalso ok y andalso ok z end))
    (* the Newell vector is (0, -1e-230, 1e100): its y component underflows on division *)
    val tilt = M.fromFaces ([ v3 (0.0,0.0,0.0), v3 (1E50,0.0,0.0), v3 (0.0,1E50,1E~280) ], [ [0,1,2] ])
    val () = check "nor when a component underflows"
      (let val { x, y, z } = M.windingNormal tilt (hd (M.facesOf tilt))
       in Real.== (y, 0.0) andalso not (Real.signBit y) andalso not (Real.signBit x) andalso Real.== (z, 1.0) end)
    val () = check "nor in a vertex normal"
      (let val { y, ... } = Array.sub (M.vertexNormals tilt, 0) in Real.== (y, 0.0) andalso not (Real.signBit y) end)
    (* the inner side y = 1 of the L faces +y, towards the vertex mean *)
    val inner = List.nth (lf, 4)
    val () = checkIntList "the inner L side" ([2,3,9,8], M.faceVertices inner)
    val () = check "windingNormal gives the outward +y" (vnear tol (M.windingNormal l inner, (0.0,1.0,0.0)))
    val () = check "faceNormal flips it to -y" (vnear tol (M.faceNormal l inner, (0.0,~1.0,0.0)))
    val () = check "L cap normals" (vnear tol (M.windingNormal l (hd lf), (0.0,0.0,~1.0))
                                    andalso vnear tol (M.windingNormal l (List.nth (lf, 1)), (0.0,0.0,1.0)))
    val flat = M.fromFaces ([ v3 (0.0,0.0,0.0), v3 (1.0,1.0,1.0), v3 (2.0,2.0,2.0) ], [ [0,1,2] ])
    val () = check "a face with no area has the zero winding normal"
      (vnear 0.0 (M.windingNormal flat (hd (M.facesOf flat)), (0.0,0.0,0.0)))
    val () = checkReal "and area 0" (0.0, M.faceArea flat (hd (M.facesOf flat)))
    val small : M.mesh = { verts = Array.fromList [ v3 (0.0,0.0,0.0) ], faces = M.facesOf c }
    val () = check "a face that does not fit the mesh is rejected"
      (raisesMesh (fn () => M.faceArea small (hd (M.facesOf c)))
       andalso raisesMesh (fn () => M.faceCentroid small (hd (M.facesOf c)))
       andalso raisesMesh (fn () => M.windingNormal small (hd (M.facesOf c))))

    val () = section "area and volume"
    val () = checkReal "cube area" (24.0, M.area c)
    val () = checkReal "cube volume" (8.0, M.signedVolume c)
    val () = checkReal "L prism area" (22.0, M.area l)
    val () = checkReal "L prism volume" (5.0, M.signedVolume l)
    val () = checkReal "tetrahedron volume" (8.0 / 3.0, M.signedVolume (M.tetrahedron ()))
    val () = checkReal "octahedron volume" (4.0 / 3.0, M.signedVolume (M.octahedron ()))
    val () = checkReal "octahedron area" (4.0 * Math.sqrt 3.0, M.area (M.octahedron ()))
    val s5 = Math.sqrt 5.0
    val () = checkReal "icosahedron volume, edge 2" (8.0 * 5.0 * (3.0 + s5) / 12.0, M.signedVolume (M.icosahedron ()))
    val () = checkReal "dodecahedron volume, edge 2/phi"
      (let val a = 4.0 / (1.0 + s5) in a * a * a * (15.0 + 7.0 * s5) / 4.0 end, M.signedVolume (M.dodecahedron ()))
    val () = checkReal "volume does not depend on position" (8.0, M.signedVolume (shifted (10.0, ~20.0, 30.0)))
    val () = checkReal "subdivision keeps the cube's volume" (8.0, M.signedVolume (M.subdivideN 3 c))
    val () = checkReal "triangulation keeps the L prism's volume" (5.0, M.signedVolume (M.triangulate l))
    val big = M.torus { major = 64, minor = 64, R = 3.0, r = 1.0 }
    val () = checkRealTol 0.3 "fine torus volume is near 2 pi^2 R r^2" (2.0 * Math.pi * Math.pi * 3.0, M.signedVolume big)
    val () = checkRealTol 0.3 "fine torus area is near 4 pi^2 R r" (4.0 * Math.pi * Math.pi * 3.0, M.area big)
    val () = check "a polygonal torus is smaller than the smooth one"
      (M.signedVolume big < 2.0 * Math.pi * Math.pi * 3.0)

    val () = section "centroid, bounding box, vertex normals"
    val () = check "cube centroid" (vnear tol (M.centroid (shifted (3.0, 4.0, 5.0)), (3.0, 4.0, 5.0)))
    val () = check "L prism vertex mean" (vnear tol (M.centroid l, (4.0/3.0, 4.0/3.0, 0.5)))
    val () = check "L prism centre of mass"
      (case M.volumeCentroid l of SOME p => vnear tol (p, (1.1, 1.1, 0.5)) | NONE => false)
    val () = check "centre of mass moves with the mesh"
      (case M.volumeCentroid (M.translate (v3 (10.0, 0.0, ~7.0)) l) of
         SOME p => vnear 1E~9 (p, (11.1, 1.1, ~6.5)) | NONE => false)
    val () = check "and ignores the winding"
      (case M.volumeCentroid (M.flip l) of SOME p => vnear tol (p, (1.1, 1.1, 0.5)) | NONE => false)
    val () = check "a flat mesh has no centre of mass" (not (isSome (M.volumeCentroid (M.grid (2, 2)))))
    val () = check "centroid of nothing is rejected" (raisesMesh (fn () => M.centroid (M.fromFaces ([], []))))
    val () = check "bbox of nothing" (not (isSome (M.bbox (M.fromFaces ([], [])))))
    val () = check "L prism bbox"
      (case M.bbox l of
         SOME { min, max } => vnear 0.0 (min, (0.0,0.0,0.0)) andalso vnear 0.0 (max, (3.0,3.0,1.0))
       | NONE => false)
    val () = check "shifted cube bbox"
      (case M.bbox (shifted (1.0, 2.0, ~3.0)) of
         SOME { min, max } => vnear 0.0 (min, (0.0,1.0,~4.0)) andalso vnear 0.0 (max, (2.0,3.0,~2.0))
       | NONE => false)
    (* signed zeros and NaN: Real.min and Real.max differ between compilers here *)
    fun boxZ zs =
      case M.bbox (M.fromFaces (List.map (fn z => v3 (1.0, z, z)) zs, [])) of
        SOME { min, max } => (#z min, #z max) | NONE => (9.0, 9.0)
    fun boxIs (zs, lo, hi) = let val (a, b) = boxZ zs in sameReal (a, lo) andalso sameReal (b, hi) end
    val nan = 0.0 / 0.0
    val () = check "bbox keeps the first of tied zeros: -0, 0" (boxIs ([~0.0, 0.0], ~0.0, ~0.0))
    val () = check "bbox keeps the first of tied zeros: 0, -0" (boxIs ([0.0, ~0.0], 0.0, 0.0))
    val () = check "bbox of a grid merged with its mirror image"
      (case M.bbox (M.merge (M.grid (1, 1), M.scale (v3 (1.0, 1.0, ~1.0)) (M.grid (1, 1)))) of
         SOME { min, max } => sameReal (#z min, 0.0) andalso sameReal (#z max, 0.0) | NONE => false)
    val () = check "bbox skips NaN, first or last"
      (boxIs ([nan, 2.0, 1.0], 1.0, 2.0) andalso boxIs ([2.0, 1.0, nan], 1.0, 2.0)
       andalso boxIs ([1.0, nan, 2.0], 1.0, 2.0))
    val () = check "unless there is nothing else" (boxIs ([nan, nan], nan, nan))

    val () = section "extreme edge lengths"
    (* a right triangle with legs s: area s^2 / 2 *)
    fun legs s = M.fromFaces ([ v3 (0.0,0.0,0.0), v3 (s,0.0,0.0), v3 (0.0,s,0.0) ], [ [0,1,2] ])
    fun areaOf m = M.faceArea m (hd (M.facesOf m))
    fun normOf m = M.windingNormal m (hd (M.facesOf m))
    val () = check "area and normal are right for legs 1e75 and 1e-75"
      (List.all (fn s => near 1E~12 (areaOf (legs s) / s / s, 0.5) andalso vnear 1E~12 (normOf (legs s), (0.0,0.0,1.0)))
         [1E75, 1E~75])
    val () = check "legs 1e150: infinite area, zero normal, as documented"
      (areaOf (legs 1E150) > 1E300 andalso vnear 0.0 (normOf (legs 1E150), (0.0,0.0,0.0)))
    val () = check "legs 1e-160: no area, zero normal, as documented"
      (sameReal (areaOf (legs 1E~160), 0.0) andalso vnear 0.0 (normOf (legs 1E~160), (0.0,0.0,0.0)))
    val r3 = 1.0 / Math.sqrt 3.0
    val vn = M.vertexNormals c
    val () = check "cube vertex normals point along the diagonals"
      (List.all (fn i => let val p = vert c i in vnear tol (Array.sub (vn, i), (r3 * #x p, r3 * #y p, r3 * #z p)) end)
                (List.tabulate (8, fn i => i)))
    val gn = M.vertexNormals (M.grid (3, 3))
    val () = check "grid vertex normals are +z" (Array.all (fn n => vnear 0.0 (n, (0.0,0.0,1.0))) gn)
    val lone = M.vertexNormals (M.fromFaces ([ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (0.0,1.0,0.0), v3 (5.0,5.0,5.0) ], [ [0,1,2] ]))
    val () = check "a vertex on no face has the zero normal" (vnear 0.0 (Array.sub (lone, 3), (0.0,0.0,0.0)))
    (* weights follow area: a 4 by 4 square in z = 0 and a 1 by 1 square in x = 0 meet at the origin *)
    val wedge = M.vertexNormals (M.fromFaces
      ( [ v3 (0.0,0.0,0.0), v3 (4.0,0.0,0.0), v3 (4.0,4.0,0.0), v3 (0.0,4.0,0.0)
        , v3 (0.0,1.0,0.0), v3 (0.0,1.0,1.0), v3 (0.0,0.0,1.0) ]
      , [ [0,1,2,3], [0,4,5,6] ] ))
    val () = check "vertex normals are weighted by area"
      (vnear tol (Array.sub (wedge, 0), (1.0 / Math.sqrt 257.0, 0.0, 16.0 / Math.sqrt 257.0)))

    val () = section "editing"
    val moved = M.translate (v3 (1.0, 2.0, 3.0)) c
    val () = check "translate" (vnear 0.0 (vert moved 0, (0.0, 1.0, 2.0)) andalso faceLists moved = faceLists c)
    val () = check "translate leaves its argument alone" (sameMesh (c, M.cube ()))
    val () = checkReal "scale multiplies the volume" (8.0 * 24.0, M.signedVolume (M.scale (v3 (2.0, 3.0, 4.0)) c))
    val () = checkReal "a mirror turns it inside out" (~8.0, M.signedVolume (M.scale (v3 (~1.0, 1.0, 1.0)) c))
    val () = check "mapVerts" (vnear 0.0 (vert (M.mapVerts (fn { x, y, z } => v3 (y, z, x + 1.0)) c) 1, (~1.0, ~1.0, 2.0)))
    (* three vertices, but face indices up to 7 *)
    val torn : M.mesh = { verts = Array.fromList [ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (0.0,1.0,0.0) ], faces = M.facesOf c }
    val one = v3 (1.0, 1.0, 1.0)
    val () = check "mapVerts, translate and scale reject a malformed mesh"
      (raisesMesh (fn () => M.mapVerts (fn p => p) torn) andalso raisesMesh (fn () => M.translate one torn)
       andalso raisesMesh (fn () => M.scale one torn))
    val () = check "numVerts, numFaces, centroid and bbox accept one, as documented"
      (M.numVerts torn = 3 andalso M.numFaces torn = 6 andalso isSome (M.bbox torn)
       andalso vnear 1E~12 (M.centroid torn, (1.0/3.0, 1.0/3.0, 0.0)))
    val two = twoCubes ()
    val () = checkIntList "merge counts" ([16, 24, 12], [ M.numVerts two, M.numEdges two, M.numFaces two ])
    val () = checkIntList "merge offsets the second mesh" ([11,10,9,8], M.faceVertices (List.nth (M.facesOf two, 6)))
    val () = checkIntList "and keeps the first" ([3,2,1,0], M.faceVertices (hd (M.facesOf two)))
    val () = check "merged vertex 8" (vnear 0.0 (vert two 8, (4.0, ~1.0, ~1.0)))
    val () = checkReal "merged volume" (16.0, M.signedVolume two)
    val () = check "merge with nothing" (sameMesh (c, M.merge (c, M.fromFaces ([], []))) andalso sameMesh (c, M.merge (M.fromFaces ([], []), c)))
    val halfFaces = List.drop (faceLists two, 6)
    val loose = M.fromFaces (Array.foldr (op ::) [] (#verts two), halfFaces)
    val packed = M.compact loose
    val () = checkInt "compact drops the unused vertices" (8, M.numVerts packed)
    val () = check "compact renumbers in order" (sameMesh (packed, shifted (5.0, 0.0, 0.0)))
    val () = check "compact leaves a full mesh alone" (sameMesh (c, M.compact c))
    val () = checkInt "compact of faceless vertices" (0, M.numVerts (M.compact (M.fromFaces ([ v3 (1.0,1.0,1.0) ], []))))
    val tc = M.triangulate c
    val () = checkIntList "triangulated cube counts" ([8, 18, 12], [ M.numVerts tc, M.numEdges tc, M.numFaces tc ])
    val () = checkInt "triangulation keeps the Euler characteristic" (2, M.euler tc)
    val () = checkReal "and the area" (24.0, M.area tc)
    val () = check "and stays closed, manifold, oriented" (M.isClosed tc andalso M.isManifold tc andalso M.isOriented tc)
    val () = check "fan from the first vertex" (List.take (faceLists tc, 2) = [ [3,2,1], [3,1,0] ])
    val () = check "triangles" (List.take (M.triangles c, 3) = [ (3,2,1), (3,1,0), (4,5,6) ])
    val () = checkInt "pentagons give three triangles each" (36, List.length (M.triangles (M.dodecahedron ())))
    val () = check "triangles of a triangle mesh" (M.triangles (M.tetrahedron ()) = [ (0,1,2), (0,3,1), (0,2,3), (1,3,2) ])

    val () = section "weld"
    val fc = faceCubes ()
    val () = checkIntList "two cubes sharing a face" ([12, 12], [ M.numVerts fc, M.numFaces fc ])
    val () = checkInt "they become one component" (1, M.components fc)
    val () = checkIntList "the second cube's shared face now uses the first's vertices"
      ([5,6,2,1], M.faceVertices (List.nth (M.facesOf fc, 11)))
    val () = checkIntList "cubes touching in a corner" ([15, 12], [ M.numVerts (cornerCubes ()), M.numFaces (cornerCubes ()) ])
    val () = checkInt "cubes apart are left alone" (16, M.numVerts (M.weld 0.0 (twoCubes ())))
    val nearly = M.merge (c, shifted (1E~4, 0.0, 0.0))
    val () = checkInt "a small tolerance does not weld 1e-4" (16, M.numVerts (M.weld 1E~5 nearly))
    val welded = M.weld 1E~3 nearly
    val () = checkIntList "a larger one does" ([8, 12], [ M.numVerts welded, M.numFaces welded ])
    val () = check "the lower-numbered vertex survives" (sameMesh (M.compact (M.fromFaces (Array.foldr (op ::) [] (#verts welded), List.take (faceLists welded, 6))), c))
    fun line xs = M.fromFaces (List.map (fn x => v3 (x, 0.0, 0.0)) xs @ [ v3 (0.0, 5.0, 0.0), v3 (0.0, 0.0, 5.0) ], [])
    val chain = M.weld 1.0 (line [0.0, 0.6, 1.2])
    val () = checkInt "welding does not chain: 0, 0.6, 1.2 with tolerance 1" (4, M.numVerts chain)
    val () = check "the kept ones are 0 and 1.2" (vnear 0.0 (vert chain 1, (1.2, 0.0, 0.0)))
    (* vertex 2 is within reach of both kept vertices; the lower-numbered one wins *)
    fun between (x0, x1) = M.weld 1.0 (M.fromFaces
      ( [ v3 (x0, 0.0, 0.0), v3 (x1, 0.0, 0.0), v3 (2.0, 0.0, 0.0), v3 (0.0, 9.0, 0.0), v3 (0.0, 0.0, 9.0) ]
      , [ [2, 3, 4] ] ))
    val () = check "of two kept vertices in reach the lower-numbered one is used"
      (faceLists (between (1.2, 2.8)) = [ [0, 2, 3] ] andalso faceLists (between (2.8, 1.2)) = [ [0, 2, 3] ])
    val () = checkInt "the tolerance is inclusive" (3, M.numVerts (M.weld 1.0 (line [0.0, 1.0])))
    val () = checkInt "across a cell border" (3, M.numVerts (M.weld 1.0 (line [0.9, 1.1])))
    val () = checkInt "across the origin" (3, M.numVerts (M.weld 1.0 (line [~0.4, 0.4])))
    val () = checkInt "negative zero equals zero" (3, M.numVerts (M.weld 0.0 (line [0.0, ~0.0])))
    val sliver = M.fromFaces ([ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (1.0,1E~6,0.0), v3 (0.0,1.0,0.0) ], [ [0,1,2], [0,2,3], [0,1,2,3] ])
    val ws = M.weld 1E~3 sliver
    val () = check "a collapsed triangle is dropped, a quad becomes a triangle"
      (faceLists ws = [ [0,1,2], [0,1,2] ] andalso M.numVerts ws = 3)
    val wrap = M.weld 1E~3 (M.fromFaces ([ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (0.0,1.0,0.0), v3 (0.0,0.0,1E~6) ], [ [0,1,2,3] ]))
    val () = check "first and last corner collapse too" (faceLists wrap = [ [0,1,2] ])
    val pinch = M.weld 1E~3 (M.fromFaces
      ( [ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (1.0,1.0,0.0), v3 (0.0,0.0,1E~6), v3 (~1.0,0.0,0.0), v3 (~1.0,~1.0,0.0) ]
      , [ [0,1,2,3,4,5] ] ))
    val () = check "a face left visiting a vertex twice is dropped" (null (M.facesOf pinch) andalso M.numVerts pinch = 5)
    val () = check "negative tolerance is rejected" (raisesMesh (fn () => M.weld ~1.0 c))
    val () = check "NaN tolerance is rejected" (raisesMesh (fn () => M.weld (0.0 / 0.0) c))
    val () = check "infinite tolerance is rejected" (raisesMesh (fn () => M.weld (1.0 / 0.0) c))
    val odd = M.fromFaces ([ v3 (0.0 / 0.0, 0.0, 0.0), v3 (0.0 / 0.0, 0.0, 0.0), v3 (1.0 / 0.0, 0.0, 0.0), v3 (1.0 / 0.0, 0.0, 0.0)
                           , v3 (1E300, 0.0, 0.0), v3 (1E300, 0.0, 0.0), v3 (1.0, 0.0, 0.0), v3 (1.0, 0.0, 0.0) ], [])
    val () = checkInt "NaN and infinite positions never weld; huge ones do" (6, M.numVerts (M.weld 1E~3 odd))
    val () = checkInt "the same at tolerance 0" (6, M.numVerts (M.weld 0.0 odd))
    fun three tol = M.numVerts (M.weld tol (M.fromFaces ([ one, one, one ], [])))
    val () = checkIntList "equal positions weld at every tolerance, however small"
      ([1, 1, 1, 1, 1, 1], List.map three [0.0, 1E~9, 1E~300, 1E~308, 1E~310, pow2 ~1074])
    (* weld against the rule in the signature, in exact integer arithmetic:
       coordinates are small multiples of a power of two and the tolerance is
       two steps. For tiny steps some x are 1.0, far from all the others. *)
    val seed = ref 1
    fun rnd n = (seed := (!seed * 75 + 74) mod 65537; !seed mod n)
    fun expected pts =
      let
        fun close ((a, b, c, f), (x, y, z, g)) =
          f = g andalso (a - x) * (a - x) + (b - y) * (b - y) + (c - z) * (c - z) <= 4
        fun go ([], kept) = List.rev kept
          | go (p :: ps, kept) = go (ps, if List.exists (fn q => close (p, q)) kept then kept else p :: kept)
      in go (pts, []) end
    fun trial e =
      let
        val step = pow2 e
        fun point _ =
          let val far = e < ~200 andalso rnd 4 = 0
          in (if far then 0 else rnd 9 - 4, rnd 9 - 4, rnd 5 - 2, far) end
        val pts = List.tabulate (40, point)
        fun place (a, b, c, far) =
          v3 (if far then 1.0 else real a * step, real b * step, real c * step)
        val w = M.weld (2.0 * step) (M.fromFaces (List.map place pts, []))
      in sameMesh (w, M.fromFaces (List.map place (expected pts), [])) end
    val () = List.app (fn e =>
      check ("weld follows its rule with steps of 2^" ^ Int.toString e)
        (List.all (fn _ => trial e) (List.tabulate (25, fn i => i))))
      [~1074, ~1060, ~1030, ~700, ~540, ~490, ~30, 0, 490, 540, 700, 1000, 1020]

    val () = section "Catmull-Clark"
    val cc = M.catmullClark c
    val () = checkIntList "cube counts" ([26, 48, 24], [ M.numVerts cc, M.numEdges cc, M.numFaces cc ])
    val () = checkInt "cube Euler characteristic" (2, M.euler cc)
    val () = check "same connectivity as subdivide" (faceLists cc = faceLists (M.subdivide c))
    val () = check "corner (1,1,1) moves to (5/9,5/9,5/9)" (vnear tol (vert cc 6, (5.0/9.0, 5.0/9.0, 5.0/9.0)))
    val () = check "every corner moves to 5/9 of itself"
      (List.all (fn i => let val p = vert c i in vnear tol (vert cc i, (5.0 * #x p / 9.0, 5.0 * #y p / 9.0, 5.0 * #z p / 9.0)) end)
                (List.tabulate (8, fn i => i)))
    val () = check "edge point of edge 0-1" (vnear tol (vert cc 10, (0.0, ~0.75, ~0.75)))
    val () = check "face point of face 0" (vnear tol (vert cc 20, (0.0, 0.0, ~1.0)))
    val () = check "valence 3: tetrahedron corner moves to 7/27 of itself"
      (vnear tol (vert (M.catmullClark (M.tetrahedron ())) 0, (7.0/27.0, 7.0/27.0, 7.0/27.0)))
    val () = check "valence 4: octahedron corner moves to 7/12 of itself"
      (vnear tol (vert (M.catmullClark (M.octahedron ())) 0, (7.0/12.0, 0.0, 0.0)))
    (* by the five-fold symmetry the corner stays on its axis; with c = 1/sqrt 5 the
       cosine between neighbours, F = (1 + 2c)/3, R = (1 + c)/2 and the rule gives
       (F + 2R + 2) / 5 of the old position *)
    val () = check "valence 5: icosahedron corner moves along its axis by the rule"
      (let val i0 = vert (M.icosahedron ()) 0
           val cs = 1.0 / Math.sqrt 5.0
           val k = ((1.0 + 2.0 * cs) / 3.0 + (1.0 + cs) + 2.0) / 5.0
       in vnear tol (vert (M.catmullClark (M.icosahedron ())) 0, (0.0, k * #y i0, k * #z i0)) end)
    fun half m = case M.bbox m of SOME { max, ... } => #x max | NONE => 0.0
    val levels = List.tabulate (5, fn k => half (M.catmullClarkN k c))
    (* the first level's face points are the old face centres, still on the box *)
    val () = checkReal "level 1 still touches the old bounding box" (1.0, List.nth (levels, 1))
    val () = check "from then on the bounding box shrinks with every level"
      (ListPair.all (fn (a, b) => b < a) (List.take (tl levels, 3), tl (tl levels)))
    val () = check "but not below the limit surface" (List.last levels > 0.8)
    val () = check "the cube stays symmetric"
      (case M.bbox (M.catmullClarkN 3 c) of
         SOME { min, max } => vnear tol (min, (~ (#x max), ~ (#x max), ~ (#x max))) andalso near tol (#x max, #y max)
                              andalso near tol (#x max, #z max)
       | NONE => false)
    val vols = List.tabulate (5, fn k => M.signedVolume (M.catmullClarkN k c))
    val () = checkReal "level 1 volume is 10/3" (10.0 / 3.0, List.nth (vols, 1))
    val () = check "the volume shrinks with every level and stays above 2.5"
      (ListPair.all (fn (a, b) => b < a) (List.take (vols, 4), tl vols) andalso List.last vols > 2.5)
    val () = check "catmullClarkN 2 is catmullClark twice" (sameMesh (M.catmullClarkN 2 c, M.catmullClark cc))
    val () = check "catmullClarkN 0 is the mesh" (sameMesh (M.catmullClarkN 0 c, c))
    val () = check "catmullClark leaves its argument alone" (sameMesh (c, M.cube ()))
    val () = check "negative level is rejected" (raisesMesh (fn () => M.catmullClarkN ~1 c))
    val g = M.grid (2, 2)
    val cg = M.catmullClark g
    val () = checkIntList "open grid counts" ([25, 16], [ M.numVerts cg, M.numFaces cg ])
    val () = check "the grid stays flat" (allVerts cg (fn p => Real.== (#z p, 0.0)))
    val () = check "a boundary vertex slides along its boundary line only" (vnear tol (vert cg 1, (1.0, 0.0, 0.0)))
    val () = check "a corner follows (prev + 6P + next) / 8" (vnear tol (vert cg 0, (0.125, 0.125, 0.0)))
    val () = check "the far corner too" (vnear tol (vert cg 8, (1.875, 1.875, 0.0)))
    val () = check "the interior vertex stays by symmetry" (vnear tol (vert cg 4, (1.0, 1.0, 0.0)))
    val () = check "a boundary edge point is the midpoint" (vnear tol (vert cg 9, (0.5, 0.0, 0.0)))
    val () = check "an interior edge point averages ends and face points" (vnear tol (vert cg 10, (1.0, 0.5, 0.0)))
    val () = check "boundary points stay on the boundary lines"
      (List.all (fn loop => List.all (fn i =>
         let val p = vert cg i
         in near tol (#x p, 0.0) orelse near tol (#x p, 2.0) orelse near tol (#y p, 0.0) orelse near tol (#y p, 2.0)
            orelse i = 0 orelse i = 2 orelse i = 6 orelse i = 8 end) loop) (M.boundaryLoops cg))
    val g3 = M.catmullClark (M.grid (3, 1))
    val () = check "boundary rule with unequal neighbours"
      (vnear tol (vert (M.catmullClark (M.mapVerts (fn { x, y, z } => v3 (x * x, y, z)) (M.grid (3, 1)))) 1, (1.25, 0.0, 0.0)))
    val () = check "uniform boundary vertex stays" (vnear tol (vert g3 2, (2.0, 0.0, 0.0)))
    val () = check "an edge on three faces is rejected" (raisesMesh (fn () => M.catmullClark (book ())))
    val () = checkString "with a message naming the edge"
      ("catmullClark: edge 0-1 is on more than two faces", meshMessage (fn () => M.catmullClark (book ())))
    val bt = M.catmullClark (M.mapVerts (fn { x, y, z } => v3 (x * x, y, z)) (bowtie ()))
    val () = check "a vertex on four boundary edges stays put" (vnear 0.0 (vert bt 2, (1.0, 1.0, 0.0)))
    val withLone = M.catmullClark (M.fromFaces (Array.foldr (op ::) [ v3 (7.0, 8.0, 9.0) ] (#verts c), faceLists c))
    val () = check "a vertex on no face stays put" (vnear 0.0 (vert withLone 8, (7.0, 8.0, 9.0)))
  in () end
end
