# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    DelaunayTriangulation([rng]; minangle=nothing, maxarea=nothing)

Constrained Delaunay triangulation of polygons.
Optionally, specify the random number generator `rng`.

If `minangle` or `maxarea` is given, points are added to improve the triangles.
Their angles are at least `minangle` (in degrees by default, 30 if not given).
Their areas are at most `maxarea` (in square meters by default, no limit if not given).
If the polygon has corners with a smaller angle than `minangle`, some triangles can have smaller angles.
These options are only available for 2D polygons.

## References

* Cheng et al. 2012. [Delaunay Mesh Generation](https://people.eecs.berkeley.edu/~jrs/meshbook.html)

### Notes

Wraps DelaunayTriangulation.jl. With `minangle` above about 33.9 degrees, the refinement may not converge.
For any internal errors, file an issue at
[DelaunayTriangulation.jl](https://github.com/JuliaGeometry/DelaunayTriangulation.jl/issues/new)
"""
struct DelaunayTriangulation{RNG<:AbstractRNG,ℳ,𝒜} <: TriangulationMethod
  rng::RNG
  minangle::ℳ
  maxarea::𝒜
end

DelaunayTriangulation(rng=Random.default_rng(); minangle=nothing, maxarea=nothing) = DelaunayTriangulation(
  rng,
  isnothing(minangle) ? nothing : asdeg(minangle),
  isnothing(maxarea) ? nothing : asarea(maxarea)
)

function discretize(poly::Polygon, method::DelaunayTriangulation)
  quality = !isnothing(method.minangle) || !isnothing(method.maxarea)
  if quality
    assertion(embeddim(poly) == 2 && manifold(poly) <: 𝔼, "minangle and maxarea are only defined for 2D polygons")
  end

  # clean up polygon if necessary
  cpoly = poly |> Repair(0) |> Repair(8) |> Repair(13)

  # handle degenerate polygons
  if nvertices(cpoly) == 1
    points = fill(vertex(cpoly, 1), 3)
    connec = [connect((1, 2, 3))]
    return SimpleMesh(points, connec)
  end

  # rings as vectors of indices, a vertex shared by two rings has one index
  points = eltype(vertices(cpoly))[]
  index = Dict{eltype(points),Int}()
  rinds = map(rings(cpoly)) do r
    map(eachvertex(r)) do p
      get!(index, p) do
        push!(points, p)
        length(points)
      end
    end
  end

  # points in a plane
  points𝔼2 = if manifold(poly) === 🌐
    [flat(p |> Proj(LatLon)) for p in points]
  elseif embeddim(poly) == 3
    proj2D(points)
  else
    points
  end
  u = unit(lentype(first(points𝔼2)))
  coords = map(p -> Tuple(ustrip.(u, to(p))), points𝔼2)

  # closed curves with the domain on the left
  rings𝔼2 = [Ring(points𝔼2[inds]) for inds in rinds]
  curves = map(enumerate(rinds)) do (i, inds)
    ccw = orientation(rings𝔼2[i]) == CCW
    (i == 1) == ccw || reverse!(inds)
    # DelaunayTriangulation.jl fails on a curve that starts on another ring
    onother(v) = any(j -> j ≠ i && points𝔼2[v] ∈ rings𝔼2[j], eachindex(rings𝔼2))
    k = something(findfirst(!onother, inds), 1)
    inds = circshift(inds, 1 - k)
    [inds; first(inds)]
  end
  bnodes = length(curves) == 1 ? only(curves) : [[curve] for curve in curves]

  # constrained Delaunay triangulation, refined if requested
  triang = triangulate(coords, boundary_nodes=bnodes, rng=method.rng)
  if quality
    T = eltype(first(coords))
    min_angle = isnothing(method.minangle) ? T(30) : T(ustrip(u"°", method.minangle))
    max_area = isnothing(method.maxarea) ? typemax(T) : T(ustrip(u^2, method.maxarea))
    refine!(triang; min_angle, max_area, rng=method.rng)
  end

  # original points are kept as they are, new points are added
  inds = sort!(collect(each_solid_vertex(triang)))
  newind = Dict(v => k for (k, v) in enumerate(inds))
  newpoints = map(inds) do v
    v ≤ length(points) ? points[v] : withcrs(poly, getxy(get_point(triang, v)) .* u)
  end
  connec = map(t -> connect(map(v -> newind[v], t)), each_solid_triangle(triang))

  SimpleMesh(newpoints, connec)
end
