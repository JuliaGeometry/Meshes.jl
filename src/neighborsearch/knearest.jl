# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    KNearestSearch(domain, k; distance=EuclideanDistance(), soft=true)

A method for searching `k` nearest neighbors in `domain` according to `distance`.

If `soft` is `true`, the search will consider the first `k` nearest neighbors
that satisfy the mask, otherwise only the true `k` nearest neighbors will be
filtered according to the mask.
"""
struct KNearestSearch{C<:CRS,T} <: BoundedNeighborSearchMethod
  tree::T
  soft::Bool
  k::Int
end

function KNearestSearch(domain::D, k::Int; distance=EuclideanDistance(), soft=true) where {D<:Domain}
  C = crs(domain)
  t = _searchtree(domain, distance)
  KNearestSearch{C,typeof(t)}(t, soft, k)
end

KNearestSearch(geoms, k; distance=EuclideanDistance(), soft=true) = KNearestSearch(GeometrySet(geoms), k; distance, soft)

maxneighbors(method::KNearestSearch) = method.k

function searchdists!(neighbors, distances, pₒ::Point, method::KNearestSearch{C}; mask=nothing) where {C<:CRS}
  t = method.tree
  k = method.k

  # mask indices if necessary
  t′ = method.soft && !isnothing(mask) ? FilteredTree(i -> mask[i], t) : t

  # adjust CRS of query point
  x = CoordRefSystems.raw(convert(C, coords(pₒ)))

  # retrieve unit of length for distances
  u = unit(lentype(C))

  inds, dists = knn(t′, x, k)

  if method.soft
    _softknn!(neighbors, distances, inds, dists, u)
  else
    _hardknn!(neighbors, distances, inds, dists, u, mask)
  end
end

function _softknn!(neighbors, distances, inds, dists, u)
  nneigh = length(inds)
  @inbounds for i in eachindex(inds, dists)
    neighbors[i] = inds[i]
    distances[i] = dists[i] * u
  end
  nneigh
end

function _hardknn!(neighbors, distances, inds, dists, u, mask)
  if isnothing(mask)
    nneigh = length(inds)
    @inbounds for i in eachindex(inds, dists)
      neighbors[i] = inds[i]
      distances[i] = dists[i] * u
    end
  else
    nneigh = 0
    @inbounds for i in eachindex(inds, dists)
      if mask[inds[i]]
        nneigh += 1
        neighbors[nneigh] = inds[i]
        distances[nneigh] = dists[i] * u
      end
    end
  end
  nneigh
end
