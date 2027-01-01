structure Tests =
struct
  open Harness
  structure M = Mesh
  fun run () =
  let
    val c = M.cube ()
    val faces = M.facesOf c

    val () = section "Euler characteristic"
    val () = checkInt "cube V-E+F = 2" (2, M.euler c)
    val () = checkInt "cube has 6 faces" (6, List.length faces)

    (* face 0 = [0,1,2,3] is the z=-1 bottom: outward normal points -z *)
    val () = section "face normals are computed (cross product), outward"
    val n0 = M.faceNormal c (List.nth (faces, 0))
    val () = checkReal "bottom normal z = -1" (~1.0, #z n0)
    val () = checkRealTol 1E~9 "bottom normal x = 0" (0.0, #x n0)
    (* face 4 = [1,2,6,5] is the x=+1 side: outward normal points +x, NOT z.
       The old hardcoded hack returned a z-normal here and was simply wrong. *)
    val n4 = M.faceNormal c (List.nth (faces, 4))
    val () = checkRealTol 1E~9 "side normal x = +1" (1.0, #x n4)
    val () = checkRealTol 1E~9 "side normal z = 0" (0.0, #z n4)
    (* unit length *)
    val () = checkRealTol 1E~9 "normal is unit length"
                 (1.0, Math.sqrt (#x n4 * #x n4 + #y n4 * #y n4 + #z n4 * #z n4))

    (* same faces over other vertex positions *)
    fun withVerts vs : M.mesh =
      { verts = Array.fromList (List.map (fn (x, y, z) => { x = x, y = y, z = z }) vs)
      , faces = faces }
    fun scaled k : M.mesh =
      { verts = Array.tabulate (8, fn i =>
          let val { x, y, z } = Array.sub (#verts c, i)
          in { x = k * x, y = k * y, z = k * z } end)
      , faces = faces }

    val () = section "face normals: collinear corners, small meshes, zeros"
    (* vertices 0,1,2 are collinear but the face has area 1 in the plane z = 0 *)
    val col = withVerts [ (0.0,0.0,0.0), (1.0,0.0,0.0), (2.0,0.0,0.0), (1.0,1.0,0.0)
                        , (0.0,0.0,1.0), (1.0,0.0,1.0), (1.0,1.0,1.0), (0.0,1.0,1.0) ]
    val nc = M.faceNormal col (List.nth (faces, 0))
    val () = checkReal "collinear corner: normal z = -1" (~1.0, #z nc)
    val () = checkReal "collinear corner: normal x = 0" (0.0, #x nc)
    fun sameNormals k =
      List.all (fn f =>
        let val a = M.faceNormal c f val b = M.faceNormal (scaled k) f
        in Real.abs (#x a - #x b) < 1E~9 andalso Real.abs (#y a - #y b) < 1E~9
           andalso Real.abs (#z a - #z b) < 1E~9 end) faces
    val () = check "cube scaled by 1e-7 has the same normals" (sameNormals 1E~7)
    val () = check "cube scaled by 1e7 has the same normals" (sameNormals 1E7)
    (* rectangle 2e7 by 2e-6: thin, but its normal is well defined *)
    val thin : M.mesh =
      { verts = Array.tabulate (8, fn i =>
          let val { x, y, z } = Array.sub (#verts c, i)
          in { x = 1E7 * x, y = 1E~6 * y, z = z } end)
      , faces = faces }
    val () = checkReal "long thin face keeps its normal"
      (~1.0, #z (M.faceNormal thin (List.nth (faces, 0))))
    val flat = withVerts (List.tabulate (8, fn i => (real i * 0.1, real i * 0.2, real i * 0.3)))
    val () = check "face with no area has the zero normal"
      (List.all (fn f =>
         let val { x, y, z } = M.faceNormal flat f
         in Real.== (x, 0.0) andalso Real.== (y, 0.0) andalso Real.== (z, 0.0) end) faces)
    val far = withVerts (List.tabulate (8, fn i =>
      (1000.0 + real i * 0.1, 2000.0 + real i * 0.2, 3000.0 + real i * 0.3)))
    val () = check "no area far from the origin: still the zero normal"
      (List.all (fn f =>
         let val { x, y, z } = M.faceNormal far f
         in Real.== (x, 0.0) andalso Real.== (y, 0.0) andalso Real.== (z, 0.0) end) faces)
    val () = check "no component is a negative zero"
      (List.all (fn f =>
         let val { x, y, z } = M.faceNormal c f
             fun ok v = not (Real.== (v, 0.0) andalso Real.signBit v)
         in ok x andalso ok y andalso ok z end) faces)

    val () = section "cube faces are wound consistently"
    (* Flatten the cube into the plane z = 0 with face 0 as the outer square. The
       centroid is then in the plane, so faceNormal keeps the sign given by the
       winding: the five inner faces must agree and the outer one must oppose. *)
    val plan = withVerts [ (~3.0,~3.0,0.0), (3.0,~3.0,0.0), (3.0,3.0,0.0), (~3.0,3.0,0.0)
                         , (~1.0,~1.0,0.0), (1.0,~1.0,0.0), (1.0,1.0,0.0), (~1.0,1.0,0.0) ]
    fun signs m = List.map (fn f => Real.sign (#z (M.faceNormal m f))) (M.facesOf m)
    val () = checkIntList "signs in the flattened cube" ([~1,1,1,1,1,1], signs plan)
    val () = checkIntList "subdivision keeps the winding"
      ([~1,~1,~1,~1] @ List.tabulate (20, fn _ => 1), signs (M.subdivide plan))

    val () = section "subdivision actually refines the mesh"
    val c2 = M.subdivide c
    (* cube quad subdivision: 6 faces -> 24 quads, 8+12+6 = 26 vertices *)
    val () = checkInt "subdivided face count 24" (24, List.length (M.facesOf c2))
    val () = checkInt "subdivided vertex count 26" (26, Array.length (#verts c2))
    val () = checkInt "subdivided euler still 2" (2, M.euler c2)
    (* a second level keeps Euler = 2 and keeps growing *)
    val c3 = M.subdivide c2
    val () = checkInt "twice-subdivided euler still 2" (2, M.euler c3)
    val () = check "twice-subdivided grew" (List.length (M.facesOf c3) > 24)

    (* added suites, one file each *)
    val () = TestBuild.run ()
    val () = TestTopo.run ()
    val () = TestGeom.run ()
    val () = TestHalfEdge.run ()
    val () = TestScale.run ()
  in Harness.run () end
end
