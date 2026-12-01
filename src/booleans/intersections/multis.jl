# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

function intersection(f, multi::Multi, geom::Geometry)
  geoms = parent(multi)

  # bounding-box prefilter
  geombox = boundingbox(geom)
  overlaps = map(geoms) do geomᵢ
    intersects(boundingbox(geomᵢ), geombox)
  end

  # filter out for sure non-intersecting results
  candidates = geoms[overlaps]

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

function intersection(f, multi₁::Multi, multi2::Multi)
  geoms₁ = parent(multi₁)
  geoms₂ = parent(multi2)

  # bounding-box prefilter
  overlaps = [
    (i, j) for i in eachindex(geoms₁) for
    j in eachindex(geoms₂) if intersects(boundingbox(geoms₁[i]), boundingbox(geoms₂[j]))
  ]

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
