(* fixtures.sml - meshes and comparison helpers shared by the added tests. *)
structure Fx =
struct
  structure M = Mesh

  fun raisesMesh (f : unit -> 'a) : bool =
    (ignore (f ()); false) handle M.Mesh _ => true | _ => false
  fun meshMessage (f : unit -> 'a) : string =
    (ignore (f ()); "no exception") handle M.Mesh s => s | e => "other: " ^ exnName e

  fun near tol (a : real, b : real) = Real.abs (a - b) <= tol
  fun vnear tol ({ x, y, z } : M.vertex, (a, b, c)) =
    near tol (x, a) andalso near tol (y, b) andalso near tol (z, c)
  fun v3 (x, y, z) : M.vertex = { x = x, y = y, z = z }
  fun faceLists (m : M.mesh) = List.map M.faceVertices (M.facesOf m)
  fun vert (m : M.mesh) i = Array.sub (#verts m, i)
  fun norm ({ x, y, z } : M.vertex) = Math.sqrt (x * x + y * y + z * z)
  fun dist (a : M.vertex, b : M.vertex) =
    norm { x = #x a - #x b, y = #y a - #y b, z = #z a - #z b }

  (* the same real down to the sign of zero; any NaN matches any NaN *)
  fun sameReal (a : real, b : real) =
    (Real.== (a, b) andalso Real.signBit a = Real.signBit b)
    orelse (Real.isNan a andalso Real.isNan b)
  fun sameVertex (p : M.vertex, q : M.vertex) =
    sameReal (#x p, #x q) andalso sameReal (#y p, #y q) andalso sameReal (#z p, #z q)

  (* same vertex count, coordinates equal by sameReal, equal faces *)
  fun sameMesh (a : M.mesh, b : M.mesh) =
    let
      val n = M.numVerts a
      fun eq i = i >= n orelse
        (sameVertex (vert a i, vert b i) andalso eq (i + 1))
    in n = M.numVerts b andalso faceLists a = faceLists b andalso eq 0 end

  (* 2^e by repeated exact doubling or halving, e >= ~1074 *)
  fun pow2 e : real =
    let fun go (0, x) = x
          | go (k, x) = if k > 0 then go (k - 1, x * 2.0) else go (k + 1, x / 2.0)
    in go (e, 1.0) end

  (* read at run time, so that compilers do not fold large arguments *)
  val hugeInt = ref 2000000000

  fun allVerts (m : M.mesh) (p : M.vertex -> bool) = Array.all p (#verts m)
  fun allFaces (m : M.mesh) (p : M.face -> bool) = List.all p (M.facesOf m)

  (* a band of n quads closed with a half twist; vertex 2i and 2i + 1 are the
     two sides of rung i *)
  fun mobius n : M.mesh =
    M.fromFaces
      ( List.tabulate (2 * n, fn k => v3 (real (k div 2), real (k mod 2), 0.0))
      , List.tabulate (n, fn i =>
          if i < n - 1 then [2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1]
          else [2 * i, 1, 0, 2 * i + 1]) )

  (* the cube with the faces numbered in `which` reversed *)
  fun cubeFlipped which : M.mesh =
    let val c = M.cube ()
        fun go (_, []) = []
          | go (i, f :: fs) =
              (if List.exists (fn k => k = i) which then List.rev f else f) :: go (i + 1, fs)
    in M.fromFaces (Array.foldr (op ::) [] (#verts c), go (0, faceLists c)) end

  fun shifted (dx, dy, dz) = M.translate (v3 (dx, dy, dz)) (M.cube ())
  (* two cubes apart, touching in one corner, and sharing a whole face *)
  fun twoCubes () = M.merge (M.cube (), shifted (5.0, 0.0, 0.0))
  fun cornerCubes () = M.weld 0.0 (M.merge (M.cube (), shifted (2.0, 2.0, 2.0)))
  fun faceCubes () = M.weld 0.0 (M.merge (M.cube (), shifted (2.0, 0.0, 0.0)))

  (* an L-shaped hexagon (a 3 by 1 bar and a 1 by 2 bar, area 5) swept from
     z = 0 to z = 1, wound outward *)
  fun lPrism () : M.mesh =
    let
      val outline = [ (0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0) ]
      fun layer z = List.map (fn (x, y) => v3 (x, y, z)) outline
    in
      M.fromFaces
        ( layer 0.0 @ layer 1.0
        , [ [5,4,3,2,1,0], [6,7,8,9,10,11] ]
          @ List.tabulate (6, fn i => [i, (i + 1) mod 6, (i + 1) mod 6 + 6, i + 6]) )
    end

  (* n triangles around vertex 0 (a closed fan: a disc with n rim vertices) *)
  fun fan n : M.mesh =
    let val tau = 2.0 * Math.pi
    in
      M.fromFaces
        ( v3 (0.0, 0.0, 0.0)
          :: List.tabulate (n, fn i =>
               let val a = tau * real i / real n in v3 (Math.cos a, Math.sin a, 0.0) end)
        , List.tabulate (n, fn i => [0, i + 1, (i + 1) mod n + 1]) )
    end

  (* three triangles on the edge 0-1 *)
  fun book () : M.mesh =
    M.fromFaces ( [ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (0.0,1.0,0.0), v3 (0.0,~1.0,0.0)
                  , v3 (0.0,0.0,1.0) ]
                , [ [0,1,2], [1,0,3], [0,1,4] ] )

  (* two quads meeting in the single vertex 2 *)
  fun bowtie () : M.mesh =
    M.fromFaces ( [ v3 (0.0,0.0,0.0), v3 (1.0,0.0,0.0), v3 (1.0,1.0,0.0), v3 (0.0,1.0,0.0)
                  , v3 (2.0,1.0,0.0), v3 (2.0,2.0,0.0), v3 (1.0,2.0,0.0) ]
                , [ [0,1,2,3], [2,4,5,6] ] )

  (* an m by n quad tube closed with a flip: a Klein bottle, closed and
     manifold but not orientable; positions are only labels *)
  fun klein (m, n) : M.mesh =
    let
      fun at (i, j) = i * n + (j mod n)
      fun quad (i, j) =
        if i < m - 1 then [at (i, j), at (i + 1, j), at (i + 1, j + 1), at (i, j + 1)]
        else [at (i, j), at (0, n - j), at (0, n - j - 1), at (i, j + 1)]
    in
      M.fromFaces
        ( List.tabulate (m * n, fn k => v3 (real (k div n), real (k mod n), 0.0))
        , List.concat (List.tabulate (m, fn i => List.tabulate (n, fn j => quad (i, j)))) )
    end

  fun primitives () =
    [ ("cube", M.cube ()), ("tetrahedron", M.tetrahedron ()), ("octahedron", M.octahedron ())
    , ("icosahedron", M.icosahedron ()), ("dodecahedron", M.dodecahedron ())
    , ("grid", M.grid (3, 2))
    , ("torus", M.torus { major = 6, minor = 4, R = 3.0, r = 1.0 }) ]
end
