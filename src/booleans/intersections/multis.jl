# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

function intersection(f, multi::Multi, geom::Geometry)
  geoms = parent(multi)

  # bounding-box prefilter
  geombox = boundingbox(geom)
  candidates = Iterators.filter(geoms) do geomᵢ
    intersects(boundingbox(geomᵢ), geombox)
  end

  # intersect each candidate geometry
  inter = map(candidates) do geomᵢ
    intersection(f, geomᵢ, geom)
  end

  # filter out non-intersecting results
  valid = filter(i -> type(i) ≠ NotIntersecting, inter)

  # return valid intersection when it exists
  if isempty(valid)
    return @IT NotIntersecting nothing f
  else
    m = maybemulti(map(get, valid))
    return @IT Intersecting m f
  end
end

function intersection(f, multi₁::Multi, multi₂::Multi)
  geoms₁ = parent(multi₁)
  geoms₂ = parent(multi₂)

  # bounding-box prefilter
  overlaps = (
    (i, j) for i in eachindex(geoms₁) for
    j in eachindex(geoms₂) if intersects(boundingbox(geoms₁[i]), boundingbox(geoms₂[j]))
  )

  # intersect each candidate geometry
  inter = map(overlaps) do (i, j)
    intersection(f, geoms₁[i], geoms₂[j])
  end

  # filter out non-intersecting results
  valid = filter(i -> type(i) ≠ NotIntersecting, inter)

  # return valid intersection when it exists
  if isempty(valid)
    return @IT NotIntersecting nothing f
  else
    m = maybemulti(map(get, valid))
    return @IT Intersecting m f
  end
end

function intersection(f, multi::MultiPolygon, poly::Polygon)
  box = boundingbox(poly)
  polys = filter(p -> intersects(boundingbox(p), box), parent(multi))
  isempty(polys) && return @IT NotIntersecting nothing f
  _clipintersection(f, maybemulti(polys), poly)
end

function intersection(f, multi₁::MultiPolygon, multi₂::MultiPolygon)
  polys₁, polys₂ = parent(multi₁), parent(multi₂)
  (isempty(polys₁) || isempty(polys₂)) && return @IT NotIntersecting nothing f

  # groups with disjoint bounding boxes have disjoint intersections
  boxes₁ = boundingbox.(polys₁)
  tree₂ = BVHTree(boundingbox.(polys₂))
  inter = map(_boxgroups(boxes₁)) do group
    inds₁, inds₂ = BitSet(), BitSet()
    for i in group
      foreachcandidate(boxes₁[i], tree₂) do j
        push!(inds₁, i)
        push!(inds₂, j)
      end
    end
    isempty(inds₁) && return nothing
    p₁ = maybemulti(polys₁[collect(inds₁)])
    p₂ = maybemulti(polys₂[collect(inds₂)])
    if p₁ isa MultiPolygon && p₂ isa MultiPolygon
      clip(p₁, p₂, GreinerHormannClipping())
    else
      p₁ ∩ p₂
    end
  end

  # a single clipping operation can itself produce disconnected polygons
  polys = [p for g in inter if !isnothing(g) for p in (g isa MultiPolygon ? parent(g) : (g,))]
  isempty(polys) && return @IT NotIntersecting nothing f
  @IT Intersecting maybemulti(polys) f
end
