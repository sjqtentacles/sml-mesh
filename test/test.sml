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
  in Harness.run () end
end
