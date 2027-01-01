(* demo.sml - the cube, its Euler characteristic and face normals, linear and
   Catmull-Clark subdivision, building a mesh from faces, primitives, topology
   queries and half-edge adjacency. Deterministic: identical output on every
   run and both compilers. *)

fun fmt n x = Real.fmt (StringCvt.FIX (SOME n)) x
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

(* ---- building and inspecting a mesh of your own ---------------------- *)

fun ints xs = "[" ^ String.concatWith "," (List.map Int.toString xs) ^ "]"
fun v (x, y, z) : Mesh.vertex = { x = x, y = y, z = z }

(* a square pyramid: base in z = 0, apex above its centre *)
val pyramid = Mesh.fromFaces
  ( [ v (0.0, 0.0, 0.0), v (2.0, 0.0, 0.0), v (2.0, 2.0, 0.0), v (0.0, 2.0, 0.0), v (1.0, 1.0, 3.0) ]
  , [ [3,2,1,0], [0,1,4], [1,2,4], [2,3,4], [3,0,4] ] )
val () = print ("\npyramid: " ^ Int.toString (Mesh.numVerts pyramid) ^ " verts, "
                ^ Int.toString (Mesh.numEdges pyramid) ^ " edges, "
                ^ Int.toString (Mesh.numFaces pyramid) ^ " faces\n")
val () = print ("  face degrees = " ^ ints (List.map Mesh.faceDegree (Mesh.facesOf pyramid)) ^ "\n")
val () = print ("  closed " ^ Bool.toString (Mesh.isClosed pyramid)
                ^ ", manifold " ^ Bool.toString (Mesh.isManifold pyramid)
                ^ ", oriented " ^ Bool.toString (Mesh.isOriented pyramid) ^ "\n")
val () = print ("  area = " ^ fmt 4 (Mesh.area pyramid) ^ ", volume = " ^ fmt 4 (Mesh.signedVolume pyramid) ^ "\n")
val () = print ("  centre of mass = "
                ^ (case Mesh.volumeCentroid pyramid of SOME c => fmtVertex c | NONE => "none") ^ "\n")
val () = print ("  a bad face is refused: "
                ^ ((ignore (Mesh.fromFaces ([ v (0.0, 0.0, 0.0) ], [ [0, 1, 2] ])); "no")
                   handle Mesh.Mesh msg => msg) ^ "\n")

(* ---- primitives ------------------------------------------------------ *)

fun pad n s = StringCvt.padRight #" " n s
fun lpad n s = StringCvt.padLeft #" " n s
val () = print "\nprimitive        V   E   F  genus     area   volume\n"
val () = List.app (fn (name, m) =>
  print (pad 13 name ^ lpad 5 (Int.toString (Mesh.numVerts m)) ^ lpad 4 (Int.toString (Mesh.numEdges m))
         ^ lpad 4 (Int.toString (Mesh.numFaces m))
         ^ lpad 7 (case Mesh.genus m of SOME g => Int.toString g | NONE => "-")
         ^ lpad 9 (fmt 3 (Mesh.area m)) ^ lpad 9 (fmt 3 (Mesh.signedVolume m)) ^ "\n"))
  [ ("tetrahedron", Mesh.tetrahedron ()), ("cube", Mesh.cube ()), ("octahedron", Mesh.octahedron ())
  , ("dodecahedron", Mesh.dodecahedron ()), ("icosahedron", Mesh.icosahedron ())
  , ("grid 3x2", Mesh.grid (3, 2))
  , ("torus 8x6", Mesh.torus { major = 8, minor = 6, R = 2.0, r = 0.5 }) ]

(* ---- topology -------------------------------------------------------- *)

val g = Mesh.grid (3, 2)
val () = print ("\ngrid 3x2 boundary loop = "
                ^ String.concatWith " " (List.map ints (Mesh.boundaryLoops g)) ^ "\n")
val two = Mesh.merge (Mesh.cube (), Mesh.translate (v (2.0, 0.0, 0.0)) (Mesh.cube ()))
val () = print ("two cubes side by side: " ^ Int.toString (Mesh.numVerts two) ^ " verts, "
                ^ Int.toString (Mesh.components two) ^ " components\n")
val glued = Mesh.weld 0.0 two
val () = print ("  after weld: " ^ Int.toString (Mesh.numVerts glued) ^ " verts, "
                ^ Int.toString (Mesh.components glued) ^ " component, manifold "
                ^ Bool.toString (Mesh.isManifold glued) ^ "\n")
val inside = Mesh.flip (Mesh.cube ())
val () = print ("flipped cube volume = " ^ fmt 1 (Mesh.signedVolume inside) ^ "\n")

(* ---- Catmull-Clark --------------------------------------------------- *)

val () = print "\nCatmull-Clark on the cube\nlevel      V      F   volume  half-width\n"
val () = List.app (fn k =>
  let val s = Mesh.catmullClarkN k (Mesh.cube ())
      val w = case Mesh.bbox s of SOME { max, ... } => #x max | NONE => 0.0
  in print (lpad 5 (Int.toString k) ^ lpad 7 (Int.toString (Mesh.numVerts s))
            ^ lpad 7 (Int.toString (Mesh.numFaces s)) ^ lpad 9 (fmt 4 (Mesh.signedVolume s))
            ^ lpad 12 (fmt 4 w) ^ "\n") end) [0, 1, 2, 3, 4]
val cc = Mesh.catmullClark (Mesh.cube ())
val () = print ("corner (1,1,1) moves to " ^ fmtVertex (Array.sub (#verts cc, 6)) ^ "\n")
val lin = Mesh.subdivideN 6 (Mesh.cube ())
val () = print ("linear split, 6 levels: " ^ Int.toString (Mesh.numVerts lin) ^ " verts, "
                ^ Int.toString (Mesh.numFaces lin) ^ " faces, volume " ^ fmt 1 (Mesh.signedVolume lin) ^ "\n")

(* ---- half-edge adjacency --------------------------------------------- *)

val h = HalfEdge.fromMesh (Mesh.grid (2, 2))
val () = print ("\nhalf-edges of a 2x2 grid: " ^ Int.toString (HalfEdge.numHalfEdges h) ^ ", edges "
                ^ Int.toString (HalfEdge.numEdges h) ^ "\n")
val () = List.app (fn i =>
  print ("  vertex " ^ Int.toString i ^ ": ring " ^ ints (HalfEdge.vertexRing h i)
         ^ ", faces " ^ ints (HalfEdge.vertexFaces h i)
         ^ (if HalfEdge.isBoundaryVertex h i then ", boundary" else ", interior") ^ "\n")) [0, 1, 4]
val () = print ("  twin of half-edge 1 = "
                ^ (case HalfEdge.twin h 1 of SOME t => Int.toString t | NONE => "none")
                ^ ", twin of half-edge 0 = "
                ^ (case HalfEdge.twin h 0 of SOME t => Int.toString t | NONE => "none") ^ "\n")
val () = print ("  a Mobius band is refused: "
                ^ ((ignore (HalfEdge.fromMesh (Mesh.fromFaces
                      ( List.tabulate (6, fn k => v (real (k div 2), real (k mod 2), 0.0))
                      , [ [0,2,3,1], [2,4,5,3], [4,1,0,5] ] ))); "no")
                   handle Mesh.Mesh msg => msg) ^ "\n")
