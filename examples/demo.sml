(* demo.sml - cube mesh construction, Euler characteristic, face normals, and
   one level of linear Catmull-Clark subdivision. Deterministic: identical
   output on every run and both compilers. *)

fun clean x = if Real.== (x, 0.0) then 0.0 else x
fun fmt n x = Real.fmt (StringCvt.FIX (SOME n)) (clean x)
fun fmtVertex ({x, y, z} : Mesh.vertex) =
  "{x=" ^ fmt 3 x ^ ", y=" ^ fmt 3 y ^ ", z=" ^ fmt 3 z ^ "}"

val () = print "sml-mesh demo\n"
val () = print "=============\n\n"

val m     = Mesh.cube ()
val faces = Mesh.facesOf m
val () = print ("cube: " ^ Int.toString (Array.length (#verts m)) ^ " verts, "
                ^ Int.toString (List.length faces) ^ " faces\n")
val () = print ("  euler = " ^ Int.toString (Mesh.euler m) ^ "\n")

val f0 = List.hd faces
val f1 = List.hd (List.tl faces)
val () = print ("  faceNormal (face 0) = " ^ fmtVertex (Mesh.faceNormal m f0) ^ "\n")
val () = print ("  faceNormal (face 1) = " ^ fmtVertex (Mesh.faceNormal m f1) ^ "\n")

val m2     = Mesh.subdivide m
val faces2 = Mesh.facesOf m2
val () = print ("\nsubdivide: " ^ Int.toString (Array.length (#verts m2)) ^ " verts, "
                ^ Int.toString (List.length faces2) ^ " faces\n")
val () = print ("  euler = " ^ Int.toString (Mesh.euler m2) ^ "\n")

val g0 = List.hd faces2
val () = print ("  faceNormal (face 0) = " ^ fmtVertex (Mesh.faceNormal m2 g0) ^ "\n")
