(* test_halfedge.sml - the HalfEdge structure. *)
structure TestHalfEdge =
struct
  open Harness
  structure M = Mesh
  structure H = HalfEdge
  open Fx

  fun upto n = List.tabulate (n, fn i => i)

  fun run () =
  let
    val c = M.cube ()
    val hc = H.fromMesh c

    val () = section "half-edge structure: invariants on every primitive"
    val () = List.app (fn (name, m) =>
      let
        val h = H.fromMesh m
        val hs = upto (H.numHalfEdges h)
        fun cycle (start, k) =
          let fun go (x, n) = let val y = H.next h x in if y = start then n else if n > k then ~1 else go (y, n + 1) end
          in go (start, 1) end
      in
        checkIntList (name ^ ": counts")
          ([ M.numVerts m, M.numFaces m, M.numEdges m, List.foldl (fn (f, s) => s + M.faceDegree f) 0 (M.facesOf m) ],
           [ H.numVerts h, H.numFaces h, H.numEdges h, H.numHalfEdges h ]);
        check (name ^ ": twin of twin") (List.all (fn x => case H.twin h x of NONE => true | SOME y => H.twin h y = SOME x) hs);
        check (name ^ ": a twin runs the other way")
          (List.all (fn x => case H.twin h x of NONE => true
                                | SOME y => H.origin h y = H.dest h x andalso H.dest h y = H.origin h x andalso y <> x) hs);
        check (name ^ ": next and prev undo each other")
          (List.all (fn x => H.prev h (H.next h x) = x andalso H.next h (H.prev h x) = x) hs);
        check (name ^ ": next stays in the face and chains the ends")
          (List.all (fn x => H.faceOf h (H.next h x) = H.faceOf h x andalso H.origin h (H.next h x) = H.dest h x) hs);
        check (name ^ ": next cycles have the face's degree")
          (List.all (fn x => cycle (x, 100) = H.faceDegree h (H.faceOf h x)) hs);
        check (name ^ ": faces read back through faceHalfEdge")
          (ListPair.allEq (fn (f, vs) =>
             let val h0 = H.faceHalfEdge h f
                 fun go (x, n) = if n = 0 then [] else H.origin h x :: go (H.next h x, n - 1)
             in go (h0, H.faceDegree h f) = vs end) (upto (H.numFaces h), faceLists m));
        check (name ^ ": round trip through toMesh") (sameMesh (m, H.toMesh h));
        check (name ^ ": valence is the length of the ring, rings are mutual")
          (List.all (fn v =>
             let val ring = H.vertexRing h v
             in List.length ring = H.valence h v
                andalso List.all (fn w => List.exists (fn u => u = v) (H.vertexRing h w)) ring end)
             (upto (H.numVerts h)));
        check (name ^ ": outgoing half-edges leave the vertex and reach the ring")
          (List.all (fn v =>
             let val out = H.outgoing h v
             in List.all (fn x => H.origin h x = v) out
                andalso List.map (H.dest h) out = List.take (H.vertexRing h v, List.length out)
                andalso List.map (H.faceOf h) out = H.vertexFaces h v end) (upto (H.numVerts h)));
        check (name ^ ": boundary vertices are those with a boundary half-edge")
          (List.all (fn v => H.isBoundaryVertex h v = List.exists (fn x => H.origin h x = v andalso H.isBoundary h x) hs)
                    (upto (H.numVerts h)))
      end) (primitives () @ [ ("L prism", lPrism ()), ("holed", M.fromFaces (Array.foldr (op ::) [] (#verts c), tl (faceLists c))) ])

    val () = section "half-edge structure: the cube"
    val () = check "every cube vertex has valence 3" (List.all (fn v => H.valence hc v = 3) (upto 8))
    val () = check "no cube vertex or half-edge is on the boundary"
      (List.all (fn v => not (H.isBoundaryVertex hc v)) (upto 8) andalso List.all (fn x => not (H.isBoundary hc x)) (upto 24))
    (* face 0 is [3,2,1,0]: half-edge 0 runs 3 -> 2; its twin is in face 3 = [2,3,7,6] *)
    val () = checkIntList "half-edge 0" ([3, 2, 0], [ H.origin hc 0, H.dest hc 0, H.faceOf hc 0 ])
    val () = check "its twin is the first half-edge of face 3" (H.twin hc 0 = SOME 12)
    val () = check "edgeFaces" (H.edgeFaces hc 0 = (0, SOME 3))
    val () = checkIntList "next and prev in face 0" ([1, 3], [ H.next hc 0, H.prev hc 0 ])
    val () = checkInt "faceHalfEdge 3" (12, H.faceHalfEdge hc 3)
    (* seen from outside, counter-clockwise round vertex 6 = (1,1,1) *)
    val () = checkIntList "ring of vertex 6" ([7, 5, 2], H.vertexRing hc 6)
    val () = checkIntList "faces round vertex 6" ([1, 4, 3], H.vertexFaces hc 6)
    val () = check "position" (vnear 0.0 (H.position hc 6, (1.0, 1.0, 1.0)))
    val () = check "the ring is counter-clockwise seen from outside"
      (let val ring = List.map (H.position hc) (H.vertexRing hc 6)
           val p = H.position hc 6
           fun d (q : M.vertex) = (#x q - #x p, #y q - #y p, #z q - #z p)
           val (ax, ay, az) = d (List.nth (ring, 0))
           val (bx, by, bz) = d (List.nth (ring, 1))
           val cx = ay * bz - az * by val cy = az * bx - ax * bz val cz = ax * by - ay * bx
       in cx * #x p + cy * #y p + cz * #z p > 0.0 end)

    val () = section "half-edge structure: boundaries"
    val hg = H.fromMesh (M.grid (2, 2))
    val () = checkIntList "interior vertex ring, counter-clockwise" ([3, 1, 5, 7], H.vertexRing hg 4)
    val () = checkIntList "corner ring runs boundary to boundary" ([1, 3], H.vertexRing hg 0)
    val () = checkIntList "edge vertex ring" ([2, 4, 0], H.vertexRing hg 1)
    val () = checkIntList "valences" ([2, 3, 2, 3, 4, 3, 2, 3, 2], List.map (H.valence hg) (upto 9))
    val () = checkIntList "faces round the edge vertex" ([1, 0], H.vertexFaces hg 1)
    val () = check "only the centre is interior"
      (List.map (H.isBoundaryVertex hg) (upto 9) = [ true, true, true, true, false, true, true, true, true ])
    val () = check "boundary half-edge 0 has no twin" (H.twin hg 0 = NONE andalso H.isBoundary hg 0)
    val () = check "edgeFaces on the boundary" (H.edgeFaces hg 0 = (0, NONE))
    val () = check "edgeFaces inside" (H.edgeFaces hg 1 = (0, SOME 1))
    val () = check "a boundary vertex starts at its boundary half-edge"
      (List.all (fn v => case H.vertexHalfEdge hg v of
                           SOME x => H.isBoundary hg x = H.isBoundaryVertex hg v andalso H.origin hg x = v
                         | NONE => false) (upto 9))
    val () = checkInt "boundary half-edges of the grid" (8, List.length (List.filter (H.isBoundary hg) (upto (H.numHalfEdges hg))))
    val lone = H.fromMesh (M.fromFaces ([ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (0.0,1.0,0.0), v3 (5.0,5.0,5.0) ], [ [0,1,2] ]))
    val () = check "a vertex on no face"
      (null (H.vertexRing lone 3) andalso H.valence lone 3 = 0 andalso H.vertexHalfEdge lone 3 = NONE
       andalso null (H.outgoing lone 3) andalso not (H.isBoundaryVertex lone 3))
    val () = checkIntList "a single triangle" ([1, 2], H.vertexRing lone 0)
    val empty = H.fromMesh (M.fromFaces ([], []))
    val () = checkInt "the empty mesh" (0, H.numHalfEdges empty + H.numVerts empty + H.numEdges empty)

    val () = section "half-edge structure: rejections"
    val () = check "cubes touching in a corner" (raisesMesh (fn () => H.fromMesh (cornerCubes ())))
    val () = check "bowtie" (raisesMesh (fn () => H.fromMesh (bowtie ())))
    val () = check "a reversed face" (raisesMesh (fn () => H.fromMesh (cubeFlipped [2])))
    val () = check "Mobius band" (raisesMesh (fn () => H.fromMesh (mobius 5)))
    val () = check "an edge on three faces" (raisesMesh (fn () => H.fromMesh (book ())))
    val () = check "cubes sharing a face" (raisesMesh (fn () => H.fromMesh (faceCubes ())))
    val () = check "a malformed mesh" (raisesMesh (fn () => H.fromMesh { verts = Array.fromList [], faces = M.facesOf c }))
    val () = checkString "message for a winding clash"
      ("HalfEdge: faces 0 and 2 disagree in winding on edge 0-1", meshMessage (fn () => H.fromMesh (cubeFlipped [2])))
    val () = checkString "message for a crowded edge"
      ("HalfEdge: edge 0-1 is on more than two faces", meshMessage (fn () => H.fromMesh (book ())))
    val () = checkString "message for a pinched vertex"
      ("HalfEdge: vertex 2 joins more than one fan of faces", meshMessage (fn () => H.fromMesh (bowtie ())))
    val () = check "a reversed cube is as good as the cube" (H.numEdges (H.fromMesh (M.flip c)) = 12)
    val () = check "out-of-range numbers are rejected"
      (List.all raisesMesh
         [ fn () => H.next hc 24, fn () => H.prev hc ~1, fn () => H.origin hc 24, fn () => H.dest hc 99
         , fn () => H.faceOf hc ~5, fn () => H.faceHalfEdge hc 6, fn () => H.faceDegree hc ~1
         , fn () => H.valence hc 8, fn () => (if H.isBoundary hc 24 then 1 else 0)
         , fn () => (if H.isBoundaryVertex hc ~1 then 1 else 0) ]
       andalso raisesMesh (fn () => H.twin hc 24) andalso raisesMesh (fn () => H.vertexRing hc 8)
       andalso raisesMesh (fn () => H.vertexFaces hc ~1) andalso raisesMesh (fn () => H.outgoing hc 8)
       andalso raisesMesh (fn () => H.position hc 8) andalso raisesMesh (fn () => H.edgeFaces hc 24)
       andalso raisesMesh (fn () => H.vertexHalfEdge hc 8))
    val m2 = H.toMesh hc
    val () = Array.update (#verts m2, 0, v3 (9.0, 9.0, 9.0))
    val () = check "toMesh hands out a fresh array" (vnear 0.0 (H.position hc 0, (~1.0, ~1.0, ~1.0)))
    val c' = M.cube ()
    val hc' = H.fromMesh c'
    val () = Array.update (#verts c', 0, v3 (9.0, 9.0, 9.0))
    val () = check "fromMesh copies the vertices" (vnear 0.0 (H.position hc' 0, (~1.0, ~1.0, ~1.0)))
  in () end
end
