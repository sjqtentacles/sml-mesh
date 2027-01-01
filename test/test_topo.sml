(* test_topo.sml - edges, closedness, manifoldness, orientation, boundary
   loops, components and genus. *)
structure TestTopo =
struct
  open Harness
  structure M = Mesh
  open Fx

  fun run () =
  let
    val c = M.cube ()
    val g22 = M.grid (2, 2)
    val mob = mobius 5
    val torus = M.torus { major = 5, minor = 3, R = 2.0, r = 0.5 }

    val () = section "edges"
    val () = check "tetrahedron edges, sorted"
      (M.edges (M.tetrahedron ()) = [ (0,1), (0,2), (0,3), (1,2), (1,3), (2,3) ])
    val () = check "cube edges, sorted"
      (M.edges c = [ (0,1), (0,3), (0,4), (1,2), (1,5), (2,3), (2,6), (3,7), (4,5), (4,7), (5,6), (6,7) ])
    val () = checkInt "cube numEdges" (12, M.numEdges c)
    val () = checkInt "book numEdges" (7, M.numEdges (book ()))
    val () = check "edge counts of a 2 by 1 grid"
      (M.edgeFaceCounts (M.grid (2, 1)) =
         [ ((0,1),1), ((0,3),1), ((1,2),1), ((1,4),2), ((2,5),1), ((3,4),1), ((4,5),1) ])
    val () = check "the book's spine is on three faces"
      (hd (M.edgeFaceCounts (book ())) = ((0,1), 3))
    val () = check "eulerCharacteristic agrees with euler"
      (List.all (fn (_, m) => M.eulerCharacteristic m = M.euler m)
                (primitives () @ [ ("", mob), ("", book ()), ("", bowtie ()), ("", lPrism ()) ]))
    val () = checkInt "a vertex on no face still counts in V" (3,
      M.eulerCharacteristic (M.fromFaces (Array.foldr (op ::) [ v3 (7.0,7.0,7.0) ] (#verts c), faceLists c)))
    val () = checkInt "empty mesh" (0, M.eulerCharacteristic (M.fromFaces ([], [])))

    val () = section "closed, manifold, oriented"
    val () = checkBool "cube is closed" (true, M.isClosed c)
    val () = checkBool "grid is not closed" (false, M.isClosed g22)
    val () = checkBool "cube minus a face is not closed" (false,
      M.isClosed (M.fromFaces (Array.foldr (op ::) [] (#verts c), tl (faceLists c))))
    val () = checkBool "book is not closed" (false, M.isClosed (book ()))
    val () = checkBool "cube is manifold" (true, M.isManifold c)
    val () = checkBool "grid is manifold" (true, M.isManifold g22)
    val () = checkBool "Mobius band is manifold" (true, M.isManifold mob)
    val () = checkBool "torus is manifold" (true, M.isManifold torus)
    val () = checkBool "book is not manifold" (false, M.isManifold (book ()))
    val () = checkBool "bowtie is not manifold" (false, M.isManifold (bowtie ()))
    val () = checkBool "cubes touching in a corner are not manifold" (false, M.isManifold (cornerCubes ()))
    val () = checkBool "but they are closed" (true, M.isClosed (cornerCubes ()))
    val () = checkBool "cubes sharing a face are not manifold" (false, M.isManifold (faceCubes ()))
    val () = checkBool "cube is oriented" (true, M.isOriented c)
    val () = checkBool "cube with a reversed face is not" (false, M.isOriented (cubeFlipped [2]))
    val () = checkBool "it is still manifold" (true, M.isManifold (cubeFlipped [2]))
    val () = checkBool "fully reversed cube is oriented" (true, M.isOriented (M.flip c))
    val () = checkBool "Mobius band is not oriented" (false, M.isOriented mob)
    val () = checkBool "two cubes apart are oriented" (true, M.isOriented (twoCubes ()))

    val () = section "boundary loops"
    val () = check "closed mesh has none" (null (M.boundaryLoops c))
    val () = check "2 by 2 grid" (M.boundaryLoops g22 = [ [0,1,2,5,8,7,6,3] ])
    val holed =
      let val g = M.grid (3, 3)
      in M.fromFaces (Array.foldr (op ::) [] (#verts g),
                      List.filter (fn f => f <> [5,6,10,9]) (faceLists g)) end
    val () = checkInt "grid with a hole has 8 faces" (8, M.numFaces holed)
    val () = check "grid with a hole: outer loop, then the hole"
      (M.boundaryLoops holed = [ [0,1,2,3,7,11,15,14,13,12,8,4], [6,5,9,10] ])
    val () = checkInt "hole: Euler characteristic 0" (0, M.eulerCharacteristic holed)
    val () = check "Mobius band has a single loop through every vertex"
      (case M.boundaryLoops mob of [l] => List.length l = 10 | _ => false)
    val () = check "cube minus a face: the face's outline, reversed"
      (M.boundaryLoops (M.fromFaces (Array.foldr (op ::) [] (#verts c), tl (faceLists c))) = [ [0,1,2,3] ])
    val () = check "bowtie boundary is rejected" (raisesMesh (fn () => M.boundaryLoops (bowtie ())))

    val () = section "components and genus"
    val () = checkInt "cube" (1, M.components c)
    val () = checkInt "two cubes apart" (2, M.components (twoCubes ()))
    val () = checkInt "cubes touching in a corner" (1, M.components (cornerCubes ()))
    val () = checkInt "three meshes" (3, M.components (M.merge (twoCubes (), g22)))
    val () = checkInt "vertices on no face are not counted" (1,
      M.components (M.fromFaces (Array.foldr (op ::) [ v3 (7.0,7.0,7.0) ] (#verts c), faceLists c)))
    val () = checkInt "empty mesh has none" (0, M.components (M.fromFaces ([], [])))
    val () = check "cube has genus 0" (M.genus c = SOME 0)
    val () = check "torus has genus 1" (M.genus torus = SOME 1)
    val () = check "two tori have genus 2" (M.genus (M.merge (torus, torus)) = SOME 2)
    val () = check "torus and cube have genus 1" (M.genus (M.merge (c, torus)) = SOME 1)
    val () = check "subdivided torus has genus 1" (M.genus (M.subdivideN 2 torus) = SOME 1)
    val () = check "badly wound cube still has genus 0" (M.genus (cubeFlipped [1, 4]) = SOME 0)
    val () = check "open grid has none" (M.genus g22 = NONE)
    val () = check "Mobius band has none" (M.genus mob = NONE)
    val kb = klein (4, 4)
    val () = check "a Klein bottle is closed and manifold with Euler characteristic 0"
      (M.isClosed kb andalso M.isManifold kb andalso M.eulerCharacteristic kb = 0)
    val () = check "but not orientable, so it has no genus" (M.genus kb = NONE andalso not (isSome (M.orient kb)))
    val () = check "cubes touching in a corner have none" (M.genus (cornerCubes ()) = NONE)
    val () = check "cubes sharing a face have none" (M.genus (faceCubes ()) = NONE)

    val () = section "flip and orient"
    val () = checkIntList "flip keeps the first vertex" ([3,0,1,2], M.faceVertices (hd (M.facesOf (M.flip c))))
    val () = check "flip twice is the identity" (sameMesh (c, M.flip (M.flip c)))
    val () = checkReal "flip negates the volume" (~8.0, M.signedVolume (M.flip c))
    val fl = M.flip c
    val () = Array.update (#verts fl, 0, v3 (9.0, 9.0, 9.0))
    val () = check "flip copies the vertices" (vnear 0.0 (vert c 0, (~1.0,~1.0,~1.0)))
    val () = check "orient leaves the cube alone" (Option.map faceLists (M.orient c) = SOME (faceLists c))
    val mended = M.orient (cubeFlipped [1, 4])
    val () = check "orient repairs two reversed faces"
      (case mended of SOME m => M.isOriented m andalso near 1E~12 (M.signedVolume m, 8.0) | NONE => false)
    val () = check "orient follows face 0 when that is the reversed one"
      (case M.orient (cubeFlipped [0]) of
         SOME m => M.isOriented m andalso near 1E~12 (M.signedVolume m, ~8.0)
                   andalso M.faceVertices (hd (M.facesOf m)) = [0,1,2,3]
       | NONE => false)
    val () = check "orient works per component"
      (case M.orient (M.merge (cubeFlipped [3], cubeFlipped [5])) of
         SOME m => M.isOriented m andalso near 1E~12 (M.signedVolume m, 16.0) | NONE => false)
    val () = check "Mobius band cannot be oriented" (not (isSome (M.orient mob)))
    val () = check "an untwisted band can"
      (isSome (M.orient (M.fromFaces (Array.foldr (op ::) [] (#verts mob),
         List.take (faceLists mob, 4) @ [ [8, 0, 1, 9] ]))))
    val () = check "book cannot be oriented" (not (isSome (M.orient (book ()))))
    val () = check "nor can one whose third page agrees with the second"
      (not (isSome (M.orient (M.fromFaces (Array.foldr (op ::) [] (#verts (book ())), [ [0,1,2], [1,0,3], [1,0,4] ])))))
    val () = check "malformed mesh is rejected, not NONE"
      (raisesMesh (fn () => M.orient { verts = Array.fromList [], faces = M.facesOf c }))
  in () end
end
