# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    ComponentsPartition()

A method for partitioning meshes into connected components.
"""
struct ComponentsPartition <: PartitionMethod end

function partitioninds(::AbstractRNG, domain::Domain, ::ComponentsPartition)
  assertion(domain isa Mesh, "connected components only defined for meshes")
  elems = collect(elements(topology(domain)))
  components(elems), Dict()
end

function components(elems::AbstractVector{<:Connectivity})
  # an element joins the current component once ≥2 of its vertices
  # were seen, and ready elements join in sweeps that follow the order
  # of the elements, starting again from the first one at the end
  einds = collect(eachindex(elems))
  offsets, incident = _incidence(elems, einds)

  seen = falses(length(offsets) - 1)
  nseen = zeros(Int, length(einds))
  taken = falses(length(einds))
  ready = falses(length(einds))
  nready = Ref(0)

  function add!(comp, i)
    push!(comp, einds[i])
    taken[i] = true
    if ready[i]
      ready[i] = false
      nready[] -= 1
    end
    for v in indices(elems[einds[i]])
      seen[v] && continue
      seen[v] = true
      for k in offsets[v]:(offsets[v + 1] - 1)
        j = incident[k]
        nseen[j] += 1
        if !taken[j] && !ready[j] && nseen[j] > 1
          ready[j] = true
          nready[] += 1
        end
      end
    end
  end

  comps = Vector{Int}[]
  start = findfirst(!, taken)
  while !isnothing(start)
    # start a new component with the first remaining element
    comp = Int[]
    push!(comps, comp)
    add!(comp, start)

    i = start
    while nready[] > 0
      next = findnext(ready, i)
      i = isnothing(next) ? findfirst(ready) : next
      add!(comp, i)
    end

    start = findnext(!, taken, start)
  end

  comps
end

# elements incident to each vertex, where the elements
# of vertex v are incident[offsets[v]:(offsets[v + 1] - 1)]
function _incidence(elems, einds)
  nverts = maximum(e -> maximum(indices(e)), elems)
  counts = zeros(Int, nverts)
  for e in elems, v in indices(e)
    counts[v] += 1
  end
  offsets = cumsum([1; counts])
  incident = Vector{Int}(undef, last(offsets) - 1)
  next = offsets[1:nverts]
  for (i, e) in enumerate(einds), v in indices(elems[e])
    incident[next[v]] = i
    next[v] += 1
  end
  offsets, incident
end
