# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    merge(object, others...)

Merge the objects into a single object.

Meshes are merged into a single mesh, i.e. the vertices
are concatenated and the connectivities are adjusted
accordingly. Geometries are merged into a `Multi`
geometry. Geometries are discretized before they are
merged with meshes. A single object is returned as is.
"""
function Base.merge(mesh::Mesh, others::Mesh...)
  isempty(others) && return mesh
  meshes = [mesh, others...]

  # concatenate vertices
  points = reduce(vcat, [vertices(m) for m in meshes])

  # concatenate connectivities
  offsets = cumsum([0; [nvertices(m) for m in meshes[begin:(end - 1)]]])
  connecs = map(meshes, offsets) do m, offset
    map(elements(topology(m))) do e
      PL = pltype(e)
      c = indices(e)
      c′ = ntuple(i -> c[i] + offset, length(c))
      connect(c′, PL)
    end
  end
  connec = reduce(vcat, connecs)

  SimpleMesh(points, connec)
end

Base.merge(geom::Geometry, others::Geometry...) =
  isempty(others) ? geom : Multi(reduce(vcat, [_mergeparts(g) for g in [geom, others...]]))

Base.merge(object::Union{Geometry,Mesh}, others::Union{Geometry,Mesh}...) =
  merge(map(discretize, [object, others...])...)

_mergeparts(m::Multi) = parent(m)
_mergeparts(g::Geometry) = [g]
