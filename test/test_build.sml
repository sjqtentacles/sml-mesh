(* test_build.sml - construction and inspection, the pre-existing exports in
   detail, primitives, and subdivideN. *)
structure TestBuild =
struct
  open Harness
  structure M = Mesh
  open Fx

  fun run () =
  let
    val c = M.cube ()
    val tri = [ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (0.0,1.0,0.0) ]

    val () = section "fromFaces, faceVertices, check"
    val quadPair = M.fromFaces (tri @ [ v3 (1.0,1.0,0.0) ], [ [0,1,3,2], [2,3,1] ])
    val () = checkInt "numVerts" (4, M.numVerts quadPair)
    val () = checkInt "numFaces" (2, M.numFaces quadPair)
    val () = check "faces come back as given" (faceLists quadPair = [ [0,1,3,2], [2,3,1] ])
    val () = checkIntList "faceDegree" ([4,3], List.map M.faceDegree (M.facesOf quadPair))
    val () = checkIntList "cube face 0" ([3,2,1,0], M.faceVertices (hd (M.facesOf c)))
    val () = checkInt "cube face 5 degree" (4, M.faceDegree (List.nth (M.facesOf c, 5)))
    val () = check "empty mesh is allowed" (M.numVerts (M.fromFaces ([], [])) = 0)
    val () = check "index too large is rejected" (raisesMesh (fn () => M.fromFaces (tri, [ [0,1,3] ])))
    val () = check "negative index is rejected" (raisesMesh (fn () => M.fromFaces (tri, [ [0,~1,2] ])))
    val () = check "two-corner face is rejected" (raisesMesh (fn () => M.fromFaces (tri, [ [0,1] ])))
    val () = check "empty face is rejected" (raisesMesh (fn () => M.fromFaces (tri, [ [] ])))
    val () = check "repeated index is rejected" (raisesMesh (fn () => M.fromFaces (tri, [ [0,1,2,1] ])))
    val () = checkString "the message names the face and the index"
      ("face 1: vertex index 9 out of range", meshMessage (fn () => M.fromFaces (tri, [ [0,1,2], [2,9,0] ])))
    val () = checkString "message for a short face"
      ("face 0: fewer than 3 vertices", meshMessage (fn () => M.fromFaces (tri, [ [2,0] ])))
    val () = checkString "message for a repeat"
      ("face 0: vertex index 2 repeated", meshMessage (fn () => M.fromFaces (tri, [ [2,0,1,2] ])))
    val () = check "check accepts the cube" ((M.check c; true) handle _ => false)
    val small : M.mesh = { verts = Array.fromList tri, faces = M.facesOf c }
    val () = check "check rejects cube faces over 3 vertices" (raisesMesh (fn () => M.check small))
    val () = checkIntList "makeFace keeps the order" ([4,2,7], M.faceVertices (M.makeFace [4,2,7]))
    val () = check "makeFace rejects 2 corners" (raisesMesh (fn () => M.makeFace [1,2]))
    val () = check "makeFace rejects a repeat" (raisesMesh (fn () => M.makeFace [5,1,2,3,5]))
    val () = check "makeFace rejects a negative index" (raisesMesh (fn () => M.makeFace [0,1,~2]))
    val hand : M.mesh = { verts = Array.fromList tri, faces = [ M.makeFace [2,1,0] ] }
    val () = check "a hand-built record passes check" ((M.check hand; true) handle _ => false)
    val () = checkReal "and works with the old faceNormal" (1.0, Real.abs (#z (M.faceNormal hand (hd (#faces hand)))))

    val () = section "cube and subdivide in detail"
    val expectN = [ (0.0,0.0,~1.0), (0.0,0.0,1.0), (0.0,~1.0,0.0), (0.0,1.0,0.0), (1.0,0.0,0.0), (~1.0,0.0,0.0) ]
    val () = check "all six cube normals, every component"
      (ListPair.allEq (fn (f, e) => vnear 1E~12 (M.faceNormal c f, e)) (M.facesOf c, expectN))
    val c1 = M.subdivide c
    val mids = [ (0.0,1.0,~1.0), (1.0,0.0,~1.0), (0.0,~1.0,~1.0), (~1.0,0.0,~1.0)
               , (0.0,~1.0,1.0), (1.0,0.0,1.0), (0.0,1.0,1.0), (~1.0,0.0,1.0)
               , (1.0,~1.0,0.0), (~1.0,~1.0,0.0), (~1.0,1.0,0.0), (1.0,1.0,0.0) ]
    val () = check "old vertices keep their place"
      (List.all (fn i => vnear 0.0 (vert c1 i, let val p = vert c i in (#x p, #y p, #z p) end))
                (List.tabulate (8, fn i => i)))
    val () = check "the 12 edge midpoints"
      (ListPair.allEq (fn (i, e) => vnear 0.0 (vert c1 i, e)) (List.tabulate (12, fn i => i + 8), mids))
    val () = check "the 6 face centroids"
      (ListPair.allEq (fn (i, e) => vnear 0.0 (vert c1 i, e)) (List.tabulate (6, fn i => i + 20), expectN))
    val () = checkIntList "first quad of the split" ([3,8,20,11], M.faceVertices (hd (M.facesOf c1)))
    fun onSurface (p : M.vertex) =
      Real.== (Real.max (Real.abs (#x p), Real.max (Real.abs (#y p), Real.abs (#z p))), 1.0)
    val c2 = M.subdivide c1
    val () = check "level 1 vertices lie on the cube" (allVerts c1 onSurface)
    val () = check "level 2 vertices lie on the cube" (allVerts c2 onSurface)
    val () = check "the 24 normals are their parents', outward"
      (ListPair.allEq (fn (f, i) => vnear 1E~12 (M.faceNormal c1 f, List.nth (expectN, i div 4)))
                      (M.facesOf c1, List.tabulate (24, fn i => i)))
    val () = checkInt "level 2 vertex count" (98, M.numVerts c2)
    val () = checkInt "level 2 face count" (96, M.numFaces c2)
    val () = checkInt "count law V' = V + E + F" (M.numVerts c1 + M.numEdges c1 + M.numFaces c1, M.numVerts c2)
    val () = check "subdivide leaves its argument alone" (sameMesh (c, M.cube ()))
    val other = M.cube ()
    val () = Array.update (#verts other, 0, v3 (9.0, 9.0, 9.0))
    val () = check "two cubes do not share an array" (vnear 0.0 (vert c 0, (~1.0,~1.0,~1.0)))
    val () = Array.update (#verts c1, 0, v3 (9.0, 9.0, 9.0))
    val () = check "subdivide copies the old vertices" (vnear 0.0 (vert c 0, (~1.0,~1.0,~1.0)))

    val () = section "primitives"
    fun counts m = [ M.numVerts m, M.numEdges m, M.numFaces m ]
    val () = checkIntList "tetrahedron V E F" ([4,6,4], counts (M.tetrahedron ()))
    val () = checkIntList "octahedron V E F" ([6,12,8], counts (M.octahedron ()))
    val () = checkIntList "icosahedron V E F" ([12,30,20], counts (M.icosahedron ()))
    val () = checkIntList "dodecahedron V E F" ([20,30,12], counts (M.dodecahedron ()))
    val () = checkIntList "cube V E F" ([8,12,6], counts (M.cube ()))
    val solids = List.filter (fn (n, _) => n <> "grid" andalso n <> "torus") (primitives ())
    val () = List.app (fn (name, m) =>
      let
        val r = norm (vert m 0)
        val lens = List.map (fn (a, b) => dist (vert m a, vert m b)) (M.edges m)
        val deg = M.faceDegree (hd (M.facesOf m))
      in
        checkInt (name ^ ": Euler characteristic 2") (2, M.euler m);
        check (name ^ ": closed, manifold, oriented")
          (M.isClosed m andalso M.isManifold m andalso M.isOriented m);
        check (name ^ ": wound outward") (M.signedVolume m > 0.0);
        check (name ^ ": every vertex at one radius") (allVerts m (fn p => near 1E~12 (norm p, r)));
        check (name ^ ": every edge one length") (List.all (fn l => near 1E~12 (l, hd lens)) lens);
        check (name ^ ": every face one degree") (allFaces m (fn f => M.faceDegree f = deg));
        check (name ^ ": winding normal is the outward normal")
          (allFaces m (fn f =>
             let val a = M.windingNormal m f val b = M.faceNormal m f
             in vnear 1E~12 (a, (#x b, #y b, #z b)) end))
      end) solids
    val () = checkReal "icosahedron edge length" (2.0, dist (vert (M.icosahedron ()) 0, vert (M.icosahedron ()) 2))
    val () = checkReal "octahedron radius" (1.0, norm (vert (M.octahedron ()) 3))
    val () = checkReal "dodecahedron radius" (Math.sqrt 3.0, norm (vert (M.dodecahedron ()) 19))
    val g = M.grid (3, 2)
    val () = checkIntList "grid V E F" ([12,17,6], counts g)
    val () = checkInt "grid Euler characteristic 1" (1, M.euler g)
    val () = checkIntList "grid face 4" ([5,6,10,9], M.faceVertices (List.nth (M.facesOf g, 4)))
    val () = check "grid vertex 6 is (2, 1, 0)" (vnear 0.0 (vert g 6, (2.0, 1.0, 0.0)))
    val () = check "grid normals are +z" (allFaces g (fn f => vnear 0.0 (M.windingNormal g f, (0.0,0.0,1.0))))
    val () = check "grid (0, 2) is rejected" (raisesMesh (fn () => M.grid (0, 2)))
    val () = check "grid (2, ~1) is rejected" (raisesMesh (fn () => M.grid (2, ~1)))
    val t = M.torus { major = 6, minor = 4, R = 3.0, r = 1.0 }
    val () = checkIntList "torus V E F" ([24,48,24], counts t)
    val () = checkInt "torus Euler characteristic 0" (0, M.euler t)
    val () = check "torus closed, manifold, oriented" (M.isClosed t andalso M.isManifold t andalso M.isOriented t)
    val () = check "torus wound outward" (M.signedVolume t > 0.0)
    val () = check "torus vertex 0 is (R + r, 0, 0)" (vnear 1E~12 (vert t 0, (4.0, 0.0, 0.0)))
    val () = check "torus vertex 1 is (R, 0, r)" (vnear 1E~12 (vert t 1, (3.0, 0.0, 1.0)))
    val () = check "torus vertices are r from the tube's centre circle"
      (allVerts t (fn { x, y, z } =>
         let val d = Math.sqrt (x * x + y * y) - 3.0 in near 1E~12 (Math.sqrt (d * d + z * z), 1.0) end))
    val () = check "torus with 2 segments is rejected"
      (raisesMesh (fn () => M.torus { major = 2, minor = 4, R = 3.0, r = 1.0 }))
    val () = check "torus with a 2-sided tube is rejected"
      (raisesMesh (fn () => M.torus { major = 5, minor = 2, R = 3.0, r = 1.0 }))

    (* 32768^2 = 2^30 is the first square count over the limit of 2^30 - 1 *)
    val () = check "a grid of 2^30 vertices is refused" (raisesMesh (fn () => M.grid (32767, 32767)))
    val () = check "so are huge counts in either place"
      (List.all (fn p => raisesMesh (fn () => M.grid p))
         [(!hugeInt, 1), (1, !hugeInt), (!hugeInt, !hugeInt), (1, 536870911), (536870911, 1)])
    val () = checkString "with a message" ("grid: too large", meshMessage (fn () => M.grid (!hugeInt, !hugeInt)))
    fun tor (a, b) = M.torus { major = a, minor = b, R = 3.0, r = 1.0 }
    val () = check "and a torus of more than 2^30 - 1 vertices"
      (List.all (fn p => raisesMesh (fn () => tor p))
         [(32768, 32768), (357913942, 3), (3, 357913942), (!hugeInt, !hugeInt)])
    val () = checkString "torus message" ("torus: too large", meshMessage (fn () => tor (!hugeInt, 3)))

    val () = section "level counts"
    (* the cube has 24 half-edges: 24 * 4^13 is over 2^30 - 1, and so are more levels *)
    val () = check "too many levels are refused"
      (List.all (fn n => raisesMesh (fn () => M.subdivideN n c) andalso raisesMesh (fn () => M.catmullClarkN n c))
         [13, 14, 40, !hugeInt])
    val () = checkString "with a message" ("subdivideN: too many levels", meshMessage (fn () => M.subdivideN 13 c))
    val dots = M.fromFaces ([ v3 (1.0, 2.0, 3.0), v3 (4.0, 5.0, 6.0) ], [])
    val () = check "a mesh without faces is the same after any number"
      (sameMesh (dots, M.subdivideN (!hugeInt) dots) andalso sameMesh (dots, M.catmullClarkN (!hugeInt) dots))

    val () = section "subdivideN"
    fun times (0, m) = m | times (k, m) = times (k - 1, M.subdivide m)
    val () = List.app (fn (name, m) =>
      check (name ^ ": subdivideN 0..3 equals repeated subdivide")
        (List.all (fn k => sameMesh (times (k, m), M.subdivideN k m)) [0, 1, 2, 3]))
      (primitives () @ [ ("L prism", lPrism ()), ("Mobius band", mobius 5), ("book", book ()) ])
    val c6 = M.subdivideN 6 c
    val () = checkInt "level 6 vertex count" (24578, M.numVerts c6)
    val () = checkInt "level 6 face count" (24576, M.numFaces c6)
    val () = checkInt "level 6 Euler characteristic" (2, M.eulerCharacteristic c6)
    val () = check "level 6 vertices lie on the cube" (allVerts c6 onSurface)
    val () = check "negative level is rejected" (raisesMesh (fn () => M.subdivideN ~1 c))
    val () = check "malformed mesh is rejected" (raisesMesh (fn () => M.subdivideN 1 small))
    val z = M.subdivideN 0 c
    val () = Array.update (#verts z, 0, v3 (9.0, 9.0, 9.0))
    val () = check "level 0 is a copy" (vnear 0.0 (vert c 0, (~1.0,~1.0,~1.0)))
  in () end
end
