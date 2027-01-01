(* test_scale.sml - every added function on inputs of 100,000 elements or
   more: a 320 by 320 grid (102,400 quads) and a fan of 100,000 triangles
   round one vertex (a vertex of valence 100,000). *)
structure TestScale =
struct
  open Harness
  structure M = Mesh
  structure H = HalfEdge
  open Fx

  fun run () =
  let
    val n = 320
    val g = M.grid (n, n)
    val () = section "large inputs: a 320 by 320 grid"
    val () = checkIntList "counts" ([103041, 205440, 102400], [ M.numVerts g, M.numEdges g, M.numFaces g ])
    val () = checkInt "Euler characteristic" (1, M.eulerCharacteristic g)
    val () = checkInt "edges" (205440, List.length (M.edges g))
    val () = checkInt "interior edges" (204160, List.length (List.filter (fn (_, k) => k = 2) (M.edgeFaceCounts g)))
    val () = check "manifold, oriented, open" (M.isManifold g andalso M.isOriented g andalso not (M.isClosed g))
    val () = check "one boundary loop of 1280" (List.map List.length (M.boundaryLoops g) = [1280])
    val () = checkInt "one component" (1, M.components g)
    val () = check "no genus" (M.genus g = NONE)
    val () = checkReal "area" (102400.0, M.area g)
    val () = checkReal "flat, so no volume" (0.0, M.signedVolume g)
    val () = check "orient keeps it" (Option.map M.numFaces (M.orient g) = SOME 102400)
    val () = check "orient repairs every other face"
      (let val faces = faceLists g
           fun alt (_, []) = [] | alt (i, f :: fs) = (if i mod 2 = 0 then f else List.rev f) :: alt (i + 1, fs)
           val bad : M.mesh = M.fromFaces (Array.foldr (op ::) [] (#verts g), List.rev (alt (0, List.rev faces)))
       in case M.orient bad of SOME m => M.isOriented m | NONE => false end)
    val () = checkReal "flip" (~1.0, #z (M.windingNormal (M.flip g) (hd (M.facesOf (M.flip g)))))
    val () = check "vertex normals" (Array.all (fn p => Real.== (#z p, 1.0)) (M.vertexNormals g))
    val () = check "bbox" (case M.bbox g of SOME { max, ... } => Real.== (#x max, 320.0) | NONE => false)
    val () = check "centroid" (vnear 1E~6 (M.centroid g, (160.0, 160.0, 0.0)))
    val tg = M.triangulate g
    val () = checkIntList "triangulate" ([204800, 307840], [ M.numFaces tg, M.numEdges tg ])
    val () = checkInt "triangles" (204800, List.length (M.triangles g))
    val dbl = M.merge (g, g)
    val () = checkInt "merge" (206082, M.numVerts dbl)
    val w = M.weld 0.0 dbl
    val () = checkIntList "weld the grid onto itself" ([103041, 204800], [ M.numVerts w, M.numFaces w ])
    val () = checkInt "weld with a tolerance" (103041, M.numVerts (M.weld 0.25 dbl))
    val () = checkInt "a tolerance of one cell keeps a checkerboard" (51521, M.numVerts (M.weld 1.0 g))
    val () = checkInt "compact" (103041, M.numVerts (M.compact dbl) div 2)
    val () = checkInt "translate and scale" (103041, M.numVerts (M.scale (v3 (2.0, 2.0, 2.0)) (M.translate (v3 (1.0, 1.0, 1.0)) g)))
    val s = M.subdivideN 1 g
    val () = checkIntList "subdivideN" ([410881, 409600], [ M.numVerts s, M.numFaces s ])
    val cc = M.catmullClark g
    val () = checkIntList "catmullClark" ([410881, 409600], [ M.numVerts cc, M.numFaces cc ])
    val () = check "catmullClark keeps interior grid points" (vnear 1E~9 (vert cc (160 * 321 + 160), (160.0, 160.0, 0.0)))
    val h = H.fromMesh g
    val () = checkIntList "half-edge counts" ([409600, 205440], [ H.numHalfEdges h, H.numEdges h ])
    val () = checkIntList "ring in the middle" ([51519, 51199, 51521, 51841], H.vertexRing h (160 * 321 + 160))
    val () = checkInt "round trip" (102400, M.numFaces (H.toMesh h))

    val k = 100000
    val f = fan k
    val () = section "large inputs: a vertex of valence 100,000"
    val () = checkIntList "counts" ([100001, 200000, 100000], [ M.numVerts f, M.numEdges f, M.numFaces f ])
    val () = check "manifold, oriented" (M.isManifold f andalso M.isOriented f)
    val () = check "boundary is the rim" (List.map List.length (M.boundaryLoops f) = [100000])
    val () = checkInt "one component" (1, M.components f)
    val () = checkRealTol 1E~6 "area is near pi" (Math.pi, M.area f)
    val hf = H.fromMesh f
    val () = checkInt "valence of the hub" (100000, H.valence hf 0)
    val () = checkInt "ring of the hub" (100000, List.length (H.vertexRing hf 0))
    val () = checkIntList "the ring starts in face order" ([1, 2, 3], List.take (H.vertexRing hf 0, 3))
    val () = checkInt "faces round the hub" (100000, List.length (H.vertexFaces hf 0))
    val () = checkIntList "rim vertex ring" ([2, 0, 100000], H.vertexRing hf 1)
    val cf = M.catmullClark f
    val () = checkInt "catmullClark" (300000, M.numFaces cf)
    val () = check "the hub stays at the centre" (vnear 1E~9 (vert cf 0, (0.0, 0.0, 0.0)))
    val () = checkInt "subdivideN" (300000, M.numFaces (M.subdivideN 1 f))
    val () = checkInt "a face with 100,000 corners" (100000, M.faceDegree (M.makeFace (List.tabulate (k, fn i => k - i))))
    val () = check "and a repeat hidden in it is found" (raisesMesh (fn () => M.makeFace (7 :: List.tabulate (k, fn i => k - i))))
    val ring = M.fromFaces (List.tl (Array.foldr (op ::) [] (#verts f)), [ List.tabulate (k, fn i => i) ])
    val () = checkRealTol 1E~6 "its area" (Math.pi, M.faceArea ring (hd (M.facesOf ring)))
    val () = checkInt "its triangles" (99998, List.length (M.triangles ring))
    val () = check "its winding normal" (vnear 1E~9 (M.windingNormal ring (hd (M.facesOf ring)), (0.0, 0.0, 1.0)))
    val () = check "its centroid" (vnear 1E~9 (M.faceCentroid ring (hd (M.facesOf ring)), (0.0, 0.0, 0.0)))
    val () = checkInt "its half-edges" (100000, H.numHalfEdges (H.fromMesh ring))
    val heap = M.fromFaces (List.tabulate (k, fn _ => v3 (1.0, 2.0, 3.0)), List.tabulate (k div 4, fn i => [4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3]))
    val wh = M.weld 0.5 heap
    val () = checkIntList "100,000 vertices in one place weld to one" ([1, 0], [ M.numVerts wh, M.numFaces wh ])
    val () = checkInt "25,000 separate quads are 25,000 components" (25000, M.components heap)
  in () end
end
