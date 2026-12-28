@testitem "Point booleans" setup = [Setup] begin
  p = cart(0, 0)
  q = cart(-1, -1)
  b = Box(cart(0, 0), cart(1, 1))
  @test p ∩ p == p
  @test q ∩ q == q
  @test p ∩ b == b ∩ p == p
  @test isnothing(p ∩ q)
  @test isnothing(q ∩ b)
end

@testitem "Segment booleans" setup = [Setup] begin
  # segments in 2D
  s1 = Segment(cart(0, 0), cart(1, 0))
  s2 = Segment(cart(0.5, 0.0), cart(2, 0))
  @test s1 ∩ s2 ≈ Segment(cart(0.5, 0.0), cart(1, 0))
  @test s2 ∩ s1 ≈ Segment(cart(0.5, 0.0), cart(1, 0))

  s1 = Segment(cart(0, 0), cart(1, -1))
  s2 = Segment(cart(0.5, -0.5), cart(1.5, -1.5))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ Segment(cart(0.5, -0.5), cart(1, -1))

  s1 = Segment(cart(0, 0), cart(1, 0))
  s2 = Segment(cart(0, 0), cart(0, 1))
  @test s1 ∩ s2 ≈ cart(0, 0)
  @test s2 ∩ s1 ≈ cart(0, 0)

  s1 = Segment(cart(0, 0), cart(1, 0))
  s2 = Segment(cart(0, 0), cart(-1, 0))
  @test s1 ∩ s2 ≈ cart(0, 0)
  @test s2 ∩ s1 ≈ cart(0, 0)

  s1 = Segment(cart(0, 0), cart(0, 1))
  s2 = Segment(cart(0, 0), cart(0, -1))
  @test s1 ∩ s2 ≈ cart(0, 0)
  @test s2 ∩ s1 ≈ cart(0, 0)

  s1 = Segment(cart(1, 1), cart(1, 2))
  s2 = Segment(cart(1, 1), cart(1, 0))
  @test s1 ∩ s2 ≈ cart(1, 1)
  @test s2 ∩ s1 ≈ cart(1, 1)

  s1 = Segment(cart(1, 1), cart(2, 1))
  s2 = Segment(cart(1, 0), cart(3, 0))
  @test s1 ∩ s2 === nothing
  @test s2 ∩ s1 === nothing

  s1 = Segment(cart(0.181429364026879, 0.546811355144474), cart(0.38282226144778, 0.107781953228536))
  s2 = Segment(cart(0.412498700935005, 0.212081819871479), cart(0.395936725690311, 0.252041094122474))
  @test s1 ∩ s2 === nothing
  @test s2 ∩ s1 === nothing

  s1 = Segment(cart(1, 2), cart(1, 0))
  s2 = Segment(cart(1, 0), cart(1, 1))
  @test s1 ∩ s2 ≈ Segment(cart(1, 1), cart(1, 0))
  @test s2 ∩ s1 ≈ Segment(cart(1, 0), cart(1, 1))

  s1 = Segment(cart(0, 0), cart(2, 0))
  s2 = Segment(cart(-2, 0), cart(-1, 0))
  s3 = Segment(cart(-1, 0), cart(-2, 0))
  @test s1 ∩ s2 === s2 ∩ s1 === nothing
  @test s1 ∩ s3 === s3 ∩ s1 === nothing

  s1 = Segment(cart(-1, 0), cart(0, 0))
  s2 = Segment(cart(0, 0), cart(2, 0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ cart(0, 0)

  s1 = Segment(cart(-1, 0), cart(1, 0))
  s2 = Segment(cart(0, 0), cart(3, 0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ Segment(cart(0, 0), cart(1, 0))

  s1 = Segment(cart(0, 0), cart(1, 0))
  s2 = Segment(cart(0, 0), cart(2, 0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ Segment(cart(0, 0), cart(1, 0))

  s1 = Segment(cart(0, 0), cart(3, 0))
  s2 = Segment(cart(1, 0), cart(2, 0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ s2

  s1 = Segment(cart(0, 0), cart(2, 0))
  s2 = Segment(cart(1, 0), cart(2, 0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ s2

  s1 = Segment(cart(0, 0), cart(2, 0))
  s2 = Segment(cart(1, 0), cart(3, 0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ Segment(cart(1, 0), cart(2, 0))

  s1 = Segment(cart(0, 0), cart(2, 0))
  s2 = Segment(cart(2, 0), cart(3, 0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ cart(2, 0)

  s1 = Segment(cart(0, 0), cart(2, 0))
  s2 = Segment(cart(3, 0), cart(4, 0))
  @test s1 ∩ s2 === s2 ∩ s1 === nothing

  s1 = Segment(cart(2, 1), cart(1, 2))
  s2 = Segment(cart(1, 0), cart(1, 1))
  @test s1 ∩ s2 === s2 ∩ s1 === nothing

  s1 = Segment(cart(1.5, 1.5), cart(3.0, 1.5))
  s2 = Segment(cart(3.0, 1.0), cart(2.0, 2.0))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ cart(2.5, 1.5)

  s1 = Segment(cart(0.94495744, 0.53224397), cart(0.94798386, 0.5344541))
  s2 = Segment(cart(0.94798386, 0.5344541), cart(0.9472896, 0.5340202))
  @test s1 ∩ s2 ≈ s2 ∩ s1 ≈ cart(0.94798386, 0.5344541)

  s₁ = Segment(cart(0, 0), cart(3, 4))
  s₂ = Segment(cart(1, 2), cart(3, -2))
  s₃ = Segment(cart(2, 0), cart(-2, 0))
  s₄ = Segment(cart(0, 0), cart(1, 2))
  s₅ = Segment(cart(1, 2), cart(3, 4))
  s₆ = Segment(cart(-1, -4 / 3), cart(0, 0))
  s₇ = Segment(cart(1, 2), cart(0, 4))
  s₈ = Segment(cart(4, 16 / 3), cart(3, 4))

  s₉ = Segment(cart(-1, 5), cart(1, 4))
  s₁₀ = Segment(cart(1, 4), cart(-1, 5))
  s₁₁ = Segment(cart(-2, 5.5), cart(-0.8, 4.9))
  s₁₂ = Segment(cart(-0.8, 4.9), cart(-2, 5.5))
  s₁₃ = Segment(cart(-0.5, 4.75), cart(0.2, 4.4))
  s₁₄ = Segment(cart(0.2, 4.4), cart(-0.5, 4.75))
  s₁₅ = Segment(cart(0.5, 4.25), cart(1, 4))
  s₁₆ = Segment(cart(1, 4), cart(0.5, 4.25))
  s₁₇ = Segment(cart(2, 3.5), cart(1.5, 3.75))
  s₁₈ = Segment(cart(1.5, 3.75), cart(2, 3.5))

  @test s₁ ∩ s₂ ≈ s₂ ∩ s₁ ≈ cart(1.2, 1.6) # CASE 1: Crossing Segments
  @test intersection(s₁, s₂) |> type == Crossing
  @test intersection(s₂, s₁) |> type == Crossing

  @test s₁ ∩ s₃ ≈ s₃ ∩ s₁ ≈ cart(0, 0) # CASE 2: EdgeTouching (s₁(0))
  @test intersection(s₁, s₃) |> type == EdgeTouching
  @test intersection(s₃, s₁) |> type == EdgeTouching

  @test s₂ ∩ s₃ ≈ s₃ ∩ s₂ ≈ cart(2, 0) # CASE 2: EdgeTouching (s₃(1))
  @test intersection(s₂, s₃) |> type == EdgeTouching
  @test intersection(s₃, s₂) |> type == EdgeTouching

  @test s₁ ∩ s₄ ≈ s₄ ∩ s₁ ≈ cart(0, 0) # CASE 3: CornerTouching (s₁(0), s₄(0))
  @test intersection(s₁, s₄) |> type == CornerTouching
  @test intersection(s₄, s₁) |> type == CornerTouching

  @test s₂ ∩ s₄ ≈ s₄ ∩ s₂ ≈ cart(1, 2) # CASE 3: CornerTouching (s₂(0), s₄(1))
  @test intersection(s₂, s₄) |> type == CornerTouching
  @test intersection(s₄, s₂) |> type == CornerTouching

  @test s₁ ∩ s₅ ≈ s₅ ∩ s₁ ≈ cart(3, 4) # CASE 3: CornerTouching (s₁(1), s₅(1))
  @test intersection(s₂, s₄) |> type == CornerTouching
  @test intersection(s₄, s₂) |> type == CornerTouching

  @test s₁ ∩ s₆ ≈ s₆ ∩ s₁ ≈ cart(0, 0) # CASE 3: CornerTouching (s₁(0), s₆(1)), collinear
  @test intersection(s₁, s₆) |> type == CornerTouching
  @test intersection(s₆, s₁) |> type == CornerTouching

  @test s₂ ∩ s₇ ≈ s₇ ∩ s₂ ≈ cart(1, 2) # CASE 3: CornerTouching (s₂(0), s₇(0)), collinear
  @test intersection(s₂, s₇) |> type == CornerTouching
  @test intersection(s₇, s₂) |> type == CornerTouching

  @test s₁ ∩ s₈ ≈ s₈ ∩ s₁ ≈ cart(3, 4) # CASE 3: CornerTouching (s₁(1), s₈(1)), collinear
  @test intersection(s₁, s₈) |> type == CornerTouching
  @test intersection(s₈, s₁) |> type == CornerTouching

  @test s₉ ∩ s₉ ≈ s₉ # CASE 4: Overlapping (same segment)
  @test intersection(s₉, s₉) |> type == Overlapping

  @test s₉ ∩ s₁₀ ≈ s₉ # CASE 4: Overlapping (same segment, flipped points)
  @test s₁₀ ∩ s₉ ≈ s₁₀
  @test intersection(s₉, s₁₀) |> type == Overlapping
  @test intersection(s₁₀, s₉) |> type == Overlapping

  @test s₉ ∩ s₁₁ ≈ s₁₁ ∩ s₉ ≈ Segment(cart(-1, 5), cart(-0.8, 4.9)) # CASE 4: Overlapping (same alignment)
  @test intersection(s₉, s₁₁) |> type == Overlapping
  @test intersection(s₁₁, s₉) |> type == Overlapping

  @test s₉ ∩ s₁₂ ≈ Segment(cart(-1, 5), cart(-0.8, 4.9)) # CASE 4: Overlapping (opposite alignment, λ = 0 involved)
  @test s₁₂ ∩ s₉ ≈ Segment(cart(-0.8, 4.9), cart(-1, 5)) # flipped Points in Segment
  @test intersection(s₉, s₁₂) |> type == Overlapping
  @test intersection(s₁₂, s₉) |> type == Overlapping

  @test s₁₀ ∩ s₁₁ ≈ Segment(cart(-0.8, 4.9), cart(-1, 5)) # CASE 4: Overlapping (opposite alignment, λ = 1 involved)
  @test s₁₁ ∩ s₁₀ ≈ Segment(cart(-1, 5), cart(-0.8, 4.9)) # flipped Points in Segment
  @test intersection(s₁₀, s₁₁) |> type == Overlapping
  @test intersection(s₁₁, s₁₀) |> type == Overlapping

  @test s₉ ∩ s₁₃ ≈ s₁₃ ∩ s₉ ≈ s₁₃ # CASE 4: Overlapping (same alignment)
  @test intersection(s₉, s₁₃) |> type == Overlapping
  @test intersection(s₁₃, s₉) |> type == Overlapping

  @test s₁₄ ∩ s₉ ≈ s₁₄ # CASE 4: Overlapping (opposite alignment)
  @test s₉ ∩ s₁₄ ≈ s₁₃ # flipped Points in Segment
  @test intersection(s₉, s₁₄) |> type == Overlapping
  @test intersection(s₁₄, s₉) |> type == Overlapping

  @test s₉ ∩ s₁₅ ≈ s₁₅ ∩ s₉ ≈ s₁₅ # CASE 4: Overlapping (same alignment, corner case)
  @test intersection(s₉, s₁₅) |> type == Overlapping
  @test intersection(s₁₅, s₉) |> type == Overlapping

  @test s₁₅ ∩ s₁₀ ≈ s₁₅ # CASE 4: Overlapping (same alignment, corner case)
  @test s₁₀ ∩ s₁₅ ≈ s₁₆ # flipped Points in Segment
  @test intersection(s₁₀, s₁₅) |> type == Overlapping
  @test intersection(s₁₅, s₁₀) |> type == Overlapping

  @test s₁₆ ∩ s₉ ≈ s₁₆ # CASE 4: Overlapping (opposite alignment, corner case)
  @test s₉ ∩ s₁₆ ≈ s₁₅ # flipped Points in Segment
  @test intersection(s₉, s₁₆) |> type == Overlapping
  @test intersection(s₁₆, s₉) |> type == Overlapping

  @test s₁₀ ∩ s₁₆ ≈ s₁₆ ∩ s₁₀ ≈ s₁₆ # CASE 4: Overlapping (same alignment, corner case)
  @test intersection(s₁₀, s₁₆) |> type == Overlapping
  @test intersection(s₁₆, s₁₀) |> type == Overlapping

  @test s₉ ∩ s₁₇ === s₁₇ ∩ s₉ === nothing # CASE 5: NotIntersecting (collinear, same alignment)
  @test intersection(s₉, s₁₇) |> type == NotIntersecting
  @test intersection(s₁₇, s₉) |> type == NotIntersecting

  @test s₁₀ ∩ s₁₇ === s₁₇ ∩ s₁₀ === nothing # CASE 5: NotIntersecting (collinear, opposite alignment)
  @test intersection(s₁₀, s₁₇) |> type == NotIntersecting
  @test intersection(s₁₇, s₁₀) |> type == NotIntersecting

  @test s₉ ∩ s₁₈ === s₁₈ ∩ s₉ === nothing # CASE 5: NotIntersecting (collinear, opposite alignment)
  @test intersection(s₉, s₁₈) |> type == NotIntersecting
  @test intersection(s₁₈, s₉) |> type == NotIntersecting

  @test s₁ ∩ s₉ === s₉ ∩ s₁ === nothing # CASE 5: NotIntersecting, one λ in range
  @test intersection(s₉, s₁) |> type == NotIntersecting
  @test intersection(s₁, s₉) |> type == NotIntersecting

  @test s₁ ∩ s₁₀ === s₁₀ ∩ s₁ === nothing # CASE 5: NotIntersecting, one λ in range
  @test intersection(s₁₀, s₁) |> type == NotIntersecting
  @test intersection(s₁, s₁₀) |> type == NotIntersecting

  @test s₃ ∩ s₉ === s₉ ∩ s₃ === nothing # CASE 5: NotIntersecting
  @test intersection(s₉, s₁) |> type == NotIntersecting
  @test intersection(s₁, s₉) |> type == NotIntersecting

  @test s₃ ∩ s₁₀ === s₁₀ ∩ s₃ === nothing # CASE 5: NotIntersecting
  @test intersection(s₁₀, s₃) |> type == NotIntersecting
  @test intersection(s₃, s₁₀) |> type == NotIntersecting

  # degenerate segments
  A = cart(0.0, 0.0)
  B = cart(0.5, 0.0)
  C = cart(1.0, 0.0)
  s₀ = Segment(A, C)
  s₁ = Segment(A, A)
  s₂ = Segment(B, B)
  s₃ = Segment(C, C)
  @test s₀ ∩ s₁ ≈ s₁ ∩ s₀ ≈ A
  @test s₀ ∩ s₂ ≈ s₂ ∩ s₀ ≈ B
  @test s₀ ∩ s₃ ≈ s₃ ∩ s₀ ≈ C
  @test intersection(s₀, s₁) |> type == CornerTouching
  @test intersection(s₀, s₂) |> type == EdgeTouching
  @test intersection(s₀, s₃) |> type == CornerTouching
  @test s₁ ∩ s₂ === s₂ ∩ s₁ === nothing
  @test s₁ ∩ s₃ === s₃ ∩ s₁ === nothing
  @test s₂ ∩ s₃ === s₃ ∩ s₂ === nothing
  @test intersection(s₁, s₂) |> type == NotIntersecting
  @test intersection(s₁, s₃) |> type == NotIntersecting
  @test intersection(s₂, s₃) |> type == NotIntersecting
  @test s₁ ∩ s₁ ≈ A
  @test s₂ ∩ s₂ ≈ B
  @test s₃ ∩ s₃ ≈ C
  @test intersection(s₁, s₁) |> type == CornerTouching
  @test intersection(s₂, s₂) |> type == CornerTouching
  @test intersection(s₃, s₃) |> type == CornerTouching

  # segments in 3D
  s1 = Segment(cart(0.0, 0.0, 0.0), cart(1.0, 0.0, 0.0))
  s2 = Segment(cart(0.5, 1.0, 0.0), cart(0.5, -1.0, 0.0))
  s3 = Segment(cart(0.5, 0.0, 0.0), cart(1.5, 0.0, 0.0))
  s4 = Segment(cart(0.0, 1.0, 0.0), cart(0.0, -2.0, 0.0))
  s5 = Segment(cart(-1.0, 1.0, 0.0), cart(2.0, -2.0, 0.0))
  s6 = Segment(cart(0.0, 0.0, 0.0), cart(0.0, 1.0, 0.0))
  s7 = Segment(cart(-1.0, 1.0, 0.0), cart(-1.0, -1.0, 0.0))
  s8 = Segment(cart(-1.0, 1.0, 1.0), cart(-1.0, -1.0, 1.0))
  s9 = Segment(cart(0.5, 1.0, 1.0), cart(0.5, -1.0, 1.0))
  s10 = Segment(cart(0.0, 1.0, 0.0), cart(1.0, 1.0, 0.0))
  s11 = Segment(cart(1.5, 0.0, 0.0), cart(2.5, 0.0, 0.0))
  s12 = Segment(cart(1.0, 0.0, 0.0), cart(2.0, 0.0, 0.0))

  @test intersection(s1, s2) |> type == Crossing
  @test s1 ∩ s2 ≈ cart(0.5, 0.0, 0.0)
  @test intersection(s1, s3) |> type == Overlapping
  @test s1 ∩ s3 ≈ Segment(cart(0.5, 0.0, 0.0), cart(1.0, 0.0, 0.0))
  @test intersection(s1, s4) |> type == EdgeTouching
  @test s1 ∩ s4 ≈ cart(0.0, 0.0, 0.0)
  @test intersection(s1, s5) |> type == EdgeTouching
  @test s1 ∩ s5 ≈ cart(0.0, 0.0, 0.0)
  @test intersection(s1, s6) |> type == CornerTouching
  @test s1 ∩ s6 ≈ cart(0.0, 0.0, 0.0)
  @test intersection(s1, s7) |> type == NotIntersecting
  @test isnothing(s1 ∩ s7)
  @test intersection(s1, s8) |> type == NotIntersecting
  @test isnothing(s1 ∩ s8)
  @test intersection(s1, s9) |> type == NotIntersecting
  @test isnothing(s1 ∩ s9)
  @test intersection(s1, s10) |> type == NotIntersecting
  @test isnothing(s1 ∩ s10)
  @test intersection(s1, s11) |> type == NotIntersecting
  @test isnothing(s1 ∩ s11)
  @test intersection(s1, s12) |> type == CornerTouching
  @test s1 ∩ s12 ≈ cart(1.0, 0.0, 0.0)

  # precision test
  s1 = Segment(cart(2.0, 2.0), cart(3.0, 1.0))
  s2 = Segment(cart(2.12505, 1.87503), cart(50000.0, 30000.0))
  s3 = Segment(cart(2.125005, 1.875003), cart(50000.0, 30000.0))
  s4 = Segment(cart(2.125005, 1.875003), cart(50002.125005, 30001.875003))
  @test s1 ∩ s2 === s2 ∩ s1 === nothing
  @test s1 ∩ s3 === s3 ∩ s1 === ((T == Float32) ? cart(2.125005, 1.875003) : nothing)
  @test s1 ∩ s4 === s4 ∩ s1 === ((T == Float32) ? cart(2.125005, 1.875003) : nothing)

  # type stability tests
  s1 = Segment(cart(0, 0), cart(1, 0))
  s2 = Segment(cart(0.5, 0.0), cart(2, 0))
  @inferred someornone(s1, s2)

  s1 = Segment(cart(0.0, 0.0, 0.0), cart(1.0, 0.0, 0.0))
  s2 = Segment(cart(0.5, 1.0, 0.0), cart(0.5, -1.0, 0.0))
  @inferred someornone(s1, s2)

  # rays and segments in 2D
  r₁ = Ray(cart(1, 0), vector(2, 1))
  s₁ = Segment(cart(0, 2), cart(2, -1)) # Crossing
  s₂ = Segment(cart(0, 2), cart(1, 0.5)) # NotIntersecting
  s₃ = Segment(cart(0, 2), cart(0.5, -0.5)) # NotIntersecting
  s₄ = Segment(cart(0.5, 1), cart(1.5, -1)) # EdgeTouching
  s₅ = Segment(cart(1.5, 0.25), cart(1.5, 2)) # EdgeTouching
  s₆ = Segment(cart(1, 0), cart(1, -1)) # CornerTouching
  s₇ = Segment(cart(0.5, -1), cart(1, 0)) # CornerTouching

  @test intersection(r₁, s₁) |> type == Crossing #CASE 1
  @test r₁ ∩ s₁ ≈ s₁ ∩ r₁ ≈ cart(1.25, 0.125)
  @test intersection(r₁, s₂) |> type == NotIntersecting # CASE 5
  @test r₁ ∩ s₂ === s₂ ∩ r₁ === nothing
  @test intersection(r₁, s₃) |> type == NotIntersecting # CASE 5
  @test r₁ ∩ s₃ === s₃ ∩ r₁ === nothing
  @test intersection(r₁, s₄) |> type == EdgeTouching # CASE 2
  @test r₁ ∩ s₄ ≈ s₄ ∩ r₁ ≈ r₁(0)
  @test intersection(r₁, s₅) |> type == EdgeTouching # CASE 2
  @test r₁ ∩ s₅ ≈ s₅ ∩ r₁ ≈ cart(1.5, 0.25)
  @test intersection(r₁, s₆) |> type == CornerTouching # CASE 3
  @test r₁ ∩ s₆ ≈ s₆ ∩ r₁ ≈ r₁(0)
  @test intersection(r₁, s₇) |> type == CornerTouching # CASE 3
  @test r₁ ∩ s₇ ≈ s₇ ∩ r₁ ≈ r₁(0)

  r₂ = Ray(cart(3, 2), vector(1, 1))
  s₈ = Segment(cart(4, 3), cart(5, 4)) # Overlapping
  s₉ = Segment(cart(2.5, 1.5), cart(3.3, 2.3)) # Overlapping s(1)
  s₁₀ = Segment(cart(3.6, 2.6), cart(2.6, 1.6)) # Overlapping s(0)
  s₁₁ = Segment(cart(2.2, 1.2), cart(3, 2)) # CornerTouching, colinear, s(1)
  s₁₂ = Segment(cart(3, 2), cart(2.4, 1.4)) # CornerTouching, colinear, s(0)
  s₁₃ = Segment(cart(3, 2), cart(3.1, 2.1)) # Overlapping s(0) = r(0)
  s₁₄ = Segment(cart(3.2, 2.2), cart(3, 2)) # Overlapping s(1) = r(0)
  s₁₅ = Segment(cart(2, 1), cart(1.6, 0.6)) # No Intersection, colinear
  s₁₆ = Segment(cart(3, 1), cart(4, 2)) # No Intersection, parallel
  @test intersection(r₂, s₈) |> type == Overlapping # CASE 4
  @test r₂ ∩ s₈ === s₈ ∩ r₂ === s₈
  @test intersection(r₂, s₉) |> type == Overlapping # CASE 4
  @test r₂ ∩ s₉ == s₉ ∩ r₂ == Segment(r₂(0), s₉(1))
  @test intersection(r₂, s₁₀) |> type == Overlapping # CASE 4
  @test r₂ ∩ s₁₀ == s₁₀ ∩ r₂ == Segment(r₂(0), s₁₀(0))
  @test intersection(r₂, s₁₁) |> type == CornerTouching # CASE 3
  @test r₂ ∩ s₁₁ ≈ s₁₁ ∩ r₂ ≈ r₂(0)
  @test intersection(r₂, s₁₂) |> type == CornerTouching # CASE 3
  @test r₂ ∩ s₁₂ ≈ s₁₂ ∩ r₂ ≈ r₂(0)
  @test intersection(r₂, s₁₃) |> type == Overlapping # CASE 4
  @test r₂ ∩ s₁₃ === s₁₃ ∩ r₂ === s₁₃
  @test intersection(r₂, s₁₄) |> type == Overlapping # CASE 4
  @test r₂ ∩ s₁₄ === s₁₄ ∩ r₂ === s₁₄
  @test intersection(r₂, s₁₅) |> type == NotIntersecting # CASE 5
  @test r₂ ∩ s₁₅ === s₁₅ ∩ r₂ === nothing
  @test intersection(r₂, s₁₆) |> type == NotIntersecting # CASE 5
  @test r₂ ∩ s₁₆ === s₁₆ ∩ r₂ === nothing

  # type stability tests
  r₁ = Ray(cart(0, 0), vector(1, 0))
  s₁ = Segment(cart(-1, -1), cart(-1, 1))
  @inferred someornone(r₁, s₁)

  # 3D test
  r₁ = Ray(cart(1, 2, 3), vector(1, 2, 3))
  s₁ = Segment(cart(1, 3, 5), cart(3, 5, 7))
  @test intersection(r₁, s₁) |> type === Crossing # CASE 1
  @test r₁ ∩ s₁ ≈ s₁ ∩ r₁ ≈ cart(2, 4, 6)

  s₂ = Segment(cart(0, 1, 2), cart(2, 3, 4))
  @test intersection(r₁, s₂) |> type === EdgeTouching # CASE 2
  @test r₁ ∩ s₂ == s₂ ∩ r₁ == r₁(0)

  s₃ = Segment(cart(0.23, 1, 2.3), cart(1, 2, 3))
  @test intersection(r₁, s₃) |> type === CornerTouching # CASE 3
  @test r₁ ∩ s₃ == s₃ ∩ r₁ == r₁(0)

  s₄ = Segment(cart(0, 0, 0), cart(2, 4, 6))
  @test intersection(r₁, s₄) |> type === Overlapping # CASE 4
  @test r₁ ∩ s₄ == s₄ ∩ r₁ == Segment(cart(1, 2, 3), cart(2, 4, 6))

  s₅ = Segment(cart(0, 0, 0), cart(0.5, 1, 1.5))
  @test intersection(r₁, s₅) |> type === NotIntersecting # CASE 5
  @test r₁ ∩ s₅ === s₅ ∩ r₁ === nothing

  l₁ = Line(cart(1, 0), cart(3, 1))
  s₁ = Segment(cart(0, 2), cart(2, -1)) # Crossing
  s₂ = Segment(cart(0.5, 1), cart(0, 0)) # NotIntersecting
  s₃ = Segment(cart(0, 2), cart(-2, 1)) # NotIntersecting
  s₄ = Segment(cart(0.5, -1), cart(1, 0)) # Touching
  s₅ = Segment(cart(1.5, 0.25), cart(1.5, 2)) # Touching
  s₆ = Segment(cart(-3, -2), cart(4, 1.5)) # Overlapping

  @test intersection(l₁, s₁) |> type == Crossing #CASE 1
  @test l₁ ∩ s₁ ≈ s₁ ∩ l₁ ≈ cart(1.25, 0.125)
  @test intersection(l₁, s₂) |> type == NotIntersecting # CASE 4
  @test l₁ ∩ s₂ === s₂ ∩ l₁ === nothing
  @test intersection(l₁, s₃) |> type == NotIntersecting # CASE 4
  @test l₁ ∩ s₃ === s₃ ∩ l₁ === nothing
  @test intersection(l₁, s₄) |> type == Touching # CASE 2
  @test l₁ ∩ s₄ ≈ s₄ ∩ l₁ ≈ s₄(1)
  @test intersection(l₁, s₅) |> type == Touching # CASE 2
  @test l₁ ∩ s₅ ≈ s₅ ∩ l₁ ≈ s₅(0)
  @test intersection(l₁, s₆) |> type == Overlapping # CASE 3
  @test l₁ ∩ s₆ ≈ s₆ ∩ l₁ ≈ s₆

  # type stability tests
  @inferred someornone(l₁, s₁)
  @inferred someornone(l₁, s₂)

  # 3D tests
  l₁ = Line(cart(1, 0, 1), cart(3, 1, 1))
  s₁ = Segment(cart(0, 2, 1), cart(2, -1, 1)) # Crossing
  s₂ = Segment(cart(0.5, 1, 1), cart(0, 0, 1)) # NotIntersecting
  s₃ = Segment(cart(0, 2, 1), cart(-2, 1, 1)) # NotIntersecting
  s₄ = Segment(cart(0.5, -1, 1), cart(1, 0, 1)) # Touching
  s₅ = Segment(cart(1.5, 0.25, 1), cart(1.5, 2, 1)) # Touching
  s₆ = Segment(cart(-3, -2, 1), cart(4, 1.5, 1)) # Overlapping
  s₇ = Segment(cart(0, 2, 1), cart(2, -1, 1.1)) # NotIntersecting

  @test intersection(l₁, s₁) |> type == Crossing #CASE 1
  @test l₁ ∩ s₁ ≈ s₁ ∩ l₁ ≈ cart(1.25, 0.125, 1)
  @test intersection(l₁, s₂) |> type == NotIntersecting # CASE 4
  @test l₁ ∩ s₂ === s₂ ∩ l₁ === nothing
  @test intersection(l₁, s₃) |> type == NotIntersecting # CASE 4
  @test l₁ ∩ s₃ === s₃ ∩ l₁ === nothing
  @test intersection(l₁, s₄) |> type == Touching # CASE 2
  @test l₁ ∩ s₄ ≈ s₄ ∩ l₁ ≈ s₄(1)
  @test intersection(l₁, s₅) |> type == Touching # CASE 2
  @test l₁ ∩ s₅ ≈ s₅ ∩ l₁ ≈ s₅(0)
  @test intersection(l₁, s₆) |> type == Overlapping # CASE 3
  @test l₁ ∩ s₆ ≈ s₆ ∩ l₁ ≈ s₆
  @test intersection(l₁, s₇) |> type == NotIntersecting # CASE 4
  @test l₁ ∩ s₇ === s₇ ∩ l₁ === nothing

  # segments and polygons in 2D
  s = Segment(cart(1, 2), cart(3, 2))
  p = Pgon([cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4)])
  @test s ∩ p ≈ p ∩ s ≈ s
  @test intersection(s, p) |> type == Intersecting
  s = Segment(cart(-1, 2), cart(5, 2))
  p = Pgon([cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4)])
  @test s ∩ p ≈ p ∩ s ≈ Segment(cart(0, 2), cart(4, 2))
  @test intersection(s, p) |> type == Intersecting
  s = Segment(cart(-1, 4), cart(7, 4))
  p = Pgon([cart(0, 0), cart(6, 0), cart(6, 6), cart(4, 6), cart(4, 2), cart(2, 2), cart(2, 6), cart(0, 6)])
  @test s ∩ p ≈ p ∩ s ≈ Multi([Segment(cart(0, 4), cart(2, 4)), Segment(cart(4, 4), cart(6, 4))])
  @test intersection(s, p) |> type == Intersecting
  s = Segment(cart(-1, 0), cart(3, 0))
  p = Pgon([cart(0, 0), cart(1, 0), cart(1, -1), cart(2, -1), cart(2, 1), cart(0, 1)])
  @test s ∩ p ≈ p ∩ s ≈ Segment(cart(0, 0), cart(2, 0))
  @test intersection(s, p) |> type == Intersecting
  s = Segment(cart(-1, 0), cart(5, 0))
  p = Pgon([cart(0, 0), cart(6, 0), cart(6, 6), cart(4, 6), cart(4, 2), cart(2, 2), cart(2, 6), cart(0, 6)])
  @test s ∩ p ≈ p ∩ s ≈ Segment(cart(0, 0), cart(5, 0))
  @test intersection(s, p) |> type == EdgeTouching
  s = Segment(cart(-1.0, 1.0), cart(1.0, -1.0))
  p = Pgon([cart(0.0, 0.0), cart(1.0, 0.0), cart(1.0, 1.0), cart(0.0, 1.0)])
  @test s ∩ p ≈ p ∩ s ≈ cart(0, 0)
  @test intersection(s, p) |> type == CornerTouching
  s = Segment(cart(-1, 2), cart(0, 2))
  p = Pgon([cart(0, 0), cart(6, 0), cart(6, 6), cart(4, 6), cart(4, 2), cart(2, 2), cart(2, 6), cart(0, 6)])
  @test s ∩ p ≈ p ∩ s ≈ cart(0, 2)
  @test intersection(s, p) |> type == Touching
  s = Segment(cart(-1, -1), cart(0, 0))
  p = Pgon([cart(0.0, 0.0), cart(1.0, 0.0), cart(1.0, 1.0), cart(0.0, 1.0)])
  @test s ∩ p ≈ p ∩ s ≈ cart(0, 0)
  @test intersection(s, p) |> type == CornerTouching
  s = Segment(cart(2, 2), cart(2, 2))
  p = Pgon([cart(0, 0), cart(6, 0), cart(6, 6), cart(4, 6), cart(4, 2), cart(2, 2), cart(2, 6), cart(0, 6)])
  @test s ∩ p ≈ p ∩ s ≈ cart(2, 2)
  @test intersection(s, p) |> type == CornerTouching
  s = Segment(cart(5, 5), cart(5, 5))
  p = Pgon([cart(0.0, 0.0), cart(1.0, 0.0), cart(1.0, 1.0), cart(0.0, 1.0)])
  @test s ∩ p === p ∩ s === nothing
  @test intersection(s, p) |> type == NotIntersecting
  s = Segment(cart(-1, 5), cart(5, 5))
  p = Pgon([cart(0.0, 0.0), cart(1.0, 0.0), cart(1.0, 1.0), cart(0.0, 1.0)])
  @test s ∩ p === p ∩ s === nothing
  @test intersection(s, p) |> type == NotIntersecting
  s = Segment(cart(3, 3), cart(3, 5))
  p = Pgon([cart(0, 0), cart(6, 0), cart(6, 6), cart(4, 6), cart(4, 2), cart(2, 2), cart(2, 6), cart(0, 6)])
  @test s ∩ p === p ∩ s === nothing
  @test intersection(s, p) |> type == NotIntersecting

  # type stability tests
  s₁ = Segment(cart(-1, 4), cart(7, 4))
  s₂ = Segment(cart(-1, 0), cart(5, 0))
  s₃ = Segment(cart(-1.0, 1.0), cart(1.0, -1.0))
  s₄ = Segment(cart(-1, 2), cart(0, 2))
  p = Pgon([cart(0, 0), cart(6, 0), cart(6, 6), cart(4, 6), cart(4, 2), cart(2, 2), cart(2, 6), cart(0, 6)])
  @inferred someornone(s₁, p)
  @inferred someornone(s₂, p)
  @inferred someornone(s₃, p)
  @inferred someornone(s₄, p)

  # geodesic segments on the ellipsoid, with crossing
  # points from IntersectTool of GeographicLib 2.8
  τ = T === Float64 ? 1e-3u"m" : 10u"m"
  near(p, q) = GeodesicDistance()(p, q) < τ

  s1 = Segment(latlon(0, 0), latlon(10, 10))
  s2 = Segment(latlon(0, 10), latlon(10, 0))
  @test intersection(s1, s2) |> type == Crossing
  @test near(s1 ∩ s2, latlon(5.05777094239977, 5))
  @test near(s2 ∩ s1, latlon(5.05777094239977, 5))

  sph(lat, lon) = Point(LatLon{GRS80S}(T(lat), T(lon)))
  s1 = Segment(sph(0, 0), sph(10, 10))
  s2 = Segment(sph(0, 10), sph(10, 0))
  @test intersection(s1, s2) |> type == Crossing
  @test near(s1 ∩ s2, sph(5.05751489682821, 5))

  s1 = Segment(latlon(-33.8688, 151.2093), latlon(51.5074, -0.1278))
  s2 = Segment(latlon(35.6762, 139.6503), latlon(-26.2041, 28.0473))
  @test intersection(s1, s2) |> type == Crossing
  @test near(s1 ∩ s2, latlon(25.69486426358655, 107.75578265545144))

  s1 = Segment(latlon(10, 179), latlon(-10, -179))
  s2 = Segment(latlon(-10, 179), latlon(10, -179))
  @test intersection(s1, s2) |> type == Crossing
  @test near(s1 ∩ s2, latlon(0, 180))

  s1 = Segment(latlon(89, 0), latlon(89, 180))
  s2 = Segment(latlon(89, 90), latlon(89, -90))
  @test intersection(s1, s2) |> type == Crossing
  @test near(s1 ∩ s2, latlon(90, 0))

  # the geodesic between two points on a parallel bulges towards the pole
  s1 = Segment(latlon(45, 0), latlon(45, 10))
  s2 = Segment(latlon(45.05, 5), latlon(46, 5))
  @test intersection(s1, s2) |> type == Crossing
  @test near(s1 ∩ s2, latlon(45.10958912530636, 5))
  s2 = Segment(latlon(44, 5), latlon(45.05, 5))
  @test intersection(s1, s2) |> type == NotIntersecting
  @test s1 ∩ s2 === s2 ∩ s1 === nothing

  # geodesics that meet beyond the segments
  s1 = Segment(latlon(0, 0), latlon(1, 1))
  s2 = Segment(latlon(0, 10), latlon(1, 9))
  @test intersection(s1, s2) |> type == NotIntersecting

  s1 = Segment(latlon(0, 0), latlon(10, 10))
  s2 = Segment(latlon(0, 0), latlon(10, -5))
  @test intersection(s1, s2) |> type == CornerTouching
  @test s1 ∩ s2 == latlon(0, 0)

  s1 = Segment(latlon(0, 0), latlon(0, 10))
  s2 = Segment(latlon(0, 5), latlon(10, 5))
  @test intersection(s1, s2) |> type == EdgeTouching
  @test s1 ∩ s2 == s2 ∩ s1 == latlon(0, 5)

  s1 = Segment(latlon(-33.8688, 151.2093), latlon(51.5074, -0.1278))
  p = s1(T(0.4))
  s2 = Segment(p, latlon(30, 60))
  @test intersection(s1, s2) |> type == EdgeTouching
  @test s1 ∩ s2 == s2 ∩ s1 == p

  s1 = Segment(latlon(0, 0), latlon(0, 10))
  s2 = Segment(latlon(0, 5), latlon(0, 15))
  @test intersection(s1, s2) |> type == Overlapping
  @test all(near.(vertices(s1 ∩ s2), (latlon(0, 5), latlon(0, 10))))

  s1 = Segment(latlon(0, 0), latlon(0, 10))
  s2 = Segment(latlon(0, 15), latlon(0, 10))
  @test intersection(s1, s2) |> type == CornerTouching
  @test s1 ∩ s2 == latlon(0, 10)

  s1 = Segment(latlon(-33.8688, 151.2093), latlon(51.5074, -0.1278))
  s2 = Segment(s1(T(0.75)), s1(T(0.25)))
  @test intersection(s1, s2) |> type == Overlapping
  @test all(near.(vertices(s1 ∩ s2), (s1(T(0.25)), s1(T(0.75)))))
  @test all(near.(vertices(s2 ∩ s1), (s1(T(0.75)), s1(T(0.25)))))

  s1 = Segment(latlon(-33.8688, 151.2093), latlon(51.5074, -0.1278))
  s2 = Segment(s1(T(0.5)), s1(T(0.75)))
  s3 = Segment(s1(T(0.8)), s1(T(0.9)))
  @test intersection(s2, s3) |> type == NotIntersecting

  s1 = Segment(latlon(0, 0), latlon(0, 10))
  s2 = Segment(latlon(0, 0), latlon(0, -5))
  @test intersection(s1, s2) |> type == CornerTouching
  @test s1 ∩ s2 == latlon(0, 0)
  s2 = Segment(latlon(0, 10), latlon(10, 10))
  @test intersection(s1, s2) |> type == CornerTouching
  @test s1 ∩ s2 == s2 ∩ s1 == latlon(0, 10)
  s2 = Segment(latlon(-5, 10), latlon(5, 10))
  @test intersection(s1, s2) |> type == EdgeTouching
  @test s1 ∩ s2 == s2 ∩ s1 == latlon(0, 10)

  # meridians, whose geodesics meet at the poles
  s1 = Segment(latlon(-1.2, 0), latlon(1, 0))
  s2 = Segment(latlon(-1.2, 1), latlon(1, 1))
  @test intersection(s1, s2) |> type == NotIntersecting
  s1 = Segment(latlon(68, -33), latlon(87, -33))
  s2 = Segment(latlon(68, -73), latlon(87, -73))
  @test intersection(s1, s2) |> type == NotIntersecting

  # endpoints nearly opposite on the ellipsoid
  s1 = Segment(latlon(3, -41), latlon(-3, 138.9))
  s2 = Segment(latlon(11, 25), latlon(-11.2, -155.3))
  @test intersection(s1, s2) |> type == NotIntersecting

  # segments on the same geodesic that reach more than halfway around it
  s1 = Segment(latlon(0, 0), latlon(0, 10))
  s2 = Segment(latlon(0, 100), latlon(0, -100))
  @test intersection(s1, s2) |> type == NotIntersecting
  @test intersection(s2, s1) |> type == NotIntersecting
  s1 = Segment(latlon(0, 0), latlon(0, 100))
  s2 = Segment(latlon(0, -150), latlon(0, 50))
  @test intersection(s1, s2) |> type == Overlapping
  @test all(near.(vertices(s1 ∩ s2), (latlon(0, 50), latlon(0, 100))))
  @test all(near.(vertices(s2 ∩ s1), (latlon(0, 100), latlon(0, 50))))
  s1 = Segment(latlon(-12.085, 74.1873), latlon(80.4456, -11.6989))
  s2 = Segment(latlon(-79.98869059334925, -179.36439338896264), latlon(10.97147877098932, 70.28737555948747))
  @test intersection(s1, s2) |> type == Overlapping
  @test all(near.(vertices(s1 ∩ s2), vertices(Segment(s1(0), s2(1)))))
  @test all(near.(vertices(s2 ∩ s1), vertices(Segment(s1(0), s2(1)))))

  # endpoint on the other segment, which meets it at a shallow angle
  s1 = Segment(latlon(86.20484554929456, 101.77737267483752), latlon(-76.21661872790034, 89.37105098728137))
  s2 = Segment(latlon(43.89645414770648, -88.61193461055052), latlon(-10.92171973307686, 91.87663429185045))
  @test intersection(s1, s2) |> type == EdgeTouching
  @test s1 ∩ s2 == s2 ∩ s1 == last(vertices(s2))

  # segment at the pole with different longitudes at its ends
  s1 = Segment(latlon(90, 0), latlon(90, 45))
  s2 = Segment(latlon(80, 0), latlon(89, 180))
  @test intersection(s1, s2) |> type == EdgeTouching
  @test s1 ∩ s2 == s2 ∩ s1 == latlon(90, 0)

  # segment in another datum, whose vertices are converted to the datum of the first
  s1 = Segment(latlon(0, 0), latlon(0, 20))
  c, d = map(lat -> Point(convert(LatLon{NAD27}, LatLon(T(lat), T(10)))), (-20, -0.00005))
  s2 = Segment(c, d)
  s3 = Segment(Point(convert(LatLon{WGS84Latest}, coords(c))), Point(convert(LatLon{WGS84Latest}, coords(d))))
  @test type(intersection(s1, s2)) == type(intersection(s1, s3))

  # geodesics on top of each other, with the cases in degrees along
  # the equator from the tests of the Intersect class in GeographicLib
  m = ustrip(length(Segment(latlon(0, 0), latlon(0, 1))))
  for (x₁, x₂, y₁, y₂, x, y) in [
    (0, 40, -20, -10, -5, 15),
    (0, 40, -10, 0, 0, 10),
    (0, 40, -8, 2, 1, 9),
    (0, 40, -2, 8, 4, 6),
    (0, 40, 0, 10, 5, 5),
    (0, 40, 2, 12, 7, 5),
    (0, 40, 15, 25, 20, 5),
    (0, 40, 30, 40, 35, 5),
    (0, 40, 32, 42, 36, 4),
    (0, 40, 38, 48, 39, 1),
    (0, 40, 40, 50, 40, 0),
    (0, 40, 50, 60, 45, -5),
    (40, 0, -20, -10, 45, 15),
    (40, 0, -10, 0, 40, 10),
    (40, 0, -8, 2, 39, 9),
    (40, 0, -2, 8, 36, 6),
    (40, 0, 0, 10, 35, 5),
    (40, 0, 2, 12, 33, 5),
    (40, 0, 15, 25, 20, 5),
    (40, 0, 30, 40, 5, 5),
    (40, 0, 32, 42, 4, 4),
    (40, 0, 38, 48, 1, 1),
    (40, 0, 40, 50, 0, 0),
    (40, 0, 50, 60, -5, -5)
  ]
    a, b, c, d = latlon(0, x₁), latlon(0, x₂), latlon(0, y₁), latlon(0, y₂)
    @test all(isapprox.(Meshes.geodesicparameters(a, b, c, d), (x * m, y * m), atol=ustrip(τ)))
    @test all(isapprox.(Meshes.geodesicparameters(c, d, a, b), (y * m, x * m), atol=ustrip(τ)))
  end

  # points in another datum are converted to the datum of the geodesic
  a, b = Point(LatLon{NAD27}(T(0), T(0))), Point(LatLon{NAD27}(T(10), T(10)))
  p = latlon(5, 5)
  q = Point(convert(LatLon{NAD27}, coords(p)))
  @test Meshes.alongacross(a, b, p) == Meshes.alongacross(a, b, q)

  # utils
  @test Meshes._sort4vals(2.5, 1.4, 1.1, 2.0) == (1.4, 2.0)
  @test Meshes._sort4vals(2.0, 1.1, 1.4, 2.5) == (1.4, 2.0)
  @test Meshes._sort4vals(2.0, 2.5, 1.1, 1.4) == (1.4, 2.0)
end

@testitem "Ray booleans" setup = [Setup] begin
  # rays in 2D
  r₁ = Ray(cart(1, 0), vector(2, 1))
  r₂ = Ray(cart(0, 2), vector(2, -3))
  r₃ = Ray(cart(0.5, 1), vector(1, -2))
  r₄ = Ray(cart(0, 2), vector(1, -3))
  r₅ = Ray(cart(4, 1.5), vector(4, 2))
  r₆ = Ray(cart(2, 0.5), vector(-0.5, -0.25))
  r₇ = Ray(cart(4, 0), vector(0, 1))
  @test intersection(r₁, r₂) |> type == Crossing #CASE 1
  @test r₁ ∩ r₂ ≈ cart(1.25, 0.125)
  @test r₁ ∩ r₇ ≈ cart(4, 1.5)
  @test intersection(r₁, r₃) |> type == EdgeTouching #CASE 2
  @test r₁ ∩ r₃ ≈ r₁(0) # origin of first ray
  @test r₅ ∩ r₇ ≈ r₅(0)
  @test intersection(r₃, r₁) |> type == EdgeTouching
  @test r₃ ∩ r₁ ≈ r₁(0) # origin of second ray
  @test r₇ ∩ r₅ ≈ r₅(0)
  @test intersection(r₂, r₄) |> type == CornerTouching #CASE 3
  @test r₂ ∩ r₄ ≈ r₂(0) ≈ r₄(0)
  @test intersection(r₅, r₁) |> type == PosOverlapping #CASE 4
  @test r₅ ∩ r₁ == r₅ # first ray
  @test intersection(r₁, r₅) |> type == PosOverlapping #CASE 4
  @test r₁ ∩ r₅ == r₅ # second ray
  @test intersection(r₁, r₆) |> type == NegOverlapping #CASE 5
  @test r₁ ∩ r₆ == Segment(r₁(0), r₆(0))
  @test intersection(r₁, r₄) |> type == NotIntersecting #CASE 6
  @test r₁ ∩ r₄ === r₄ ∩ r₁ === nothing

  # lines and rays in 2D
  l₁ = Line(cart(0, 0), cart(4, 5))
  r₁ = Ray(cart(3, 4), vector(1, -2)) # crossing ray
  r₂ = Ray(cart(1, 1.25), vector(1, 0.3)) # touching ray
  r₃ = Ray(cart(-1, -1.25), vector(-1, -1.25)) # overlapping ray
  r₄ = Ray(cart(1, 3), vector(1, 1.25)) # parallel ray
  r₅ = Ray(cart(1, 1), vector(1, -1)) # no Intersection
  @test l₁ ∩ r₁ ≈ r₁ ∩ l₁ ≈ cart(3.0769230769230766, 3.846153846153846) # CASE 1
  @test intersection(l₁, r₁) |> type === Crossing
  @test l₁ ∩ r₂ == r₂ ∩ l₁ == r₂(0) # CASE 2
  @test intersection(l₁, r₂) |> type === Touching
  @test l₁ ∩ r₃ == r₃ ∩ l₁ == r₃ # CASE 3
  @test intersection(l₁, r₃) |> type === Overlapping
  @test l₁ ∩ r₄ == r₄ ∩ l₁ === nothing # CASE 4 parallel
  @test intersection(l₁, r₄) |> type === NotIntersecting
  @test l₁ ∩ r₅ == r₅ ∩ l₁ === nothing # CASE 4 no intersection
  @test intersection(l₁, r₅) |> type === NotIntersecting

  # type stability tests
  @inferred someornone(l₁, r₁)
  @inferred someornone(l₁, r₅)

  # lines and rays in 3D
  l₁ = Line(cart(0, 0, 0.1), cart(4, 5, 0.1))
  r₁ = Ray(cart(3, 4, 0.1), vector(1, -2, 0)) # crossing ray
  r₂ = Ray(cart(1, 1.25, 0.1), vector(1, 0.3, 0)) # touching ray
  r₃ = Ray(cart(-1, -1.25, 0.1), vector(-1, -1.25, 0)) # overlapping ray
  r₄ = Ray(cart(1, 3, 0.1), vector(1, 1.25, 0)) # parallel ray
  r₅ = Ray(cart(1, 1, 0.1), vector(1, -1, 0)) # no Intersection
  r₆ = Ray(cart(3, 4, 0), vector(1, -2, 1)) # crossing ray
  @test l₁ ∩ r₁ ≈ r₁ ∩ l₁ ≈ cart(3.0769230769230766, 3.846153846153846, 0.1) # CASE 1
  @test intersection(l₁, r₁) |> type === Crossing
  @test l₁ ∩ r₂ == r₂ ∩ l₁ == r₂(0) # CASE 2
  @test intersection(l₁, r₂) |> type === Touching
  @test l₁ ∩ r₃ == r₃ ∩ l₁ == r₃ # CASE 3
  @test intersection(l₁, r₃) |> type === Overlapping
  @test l₁ ∩ r₄ == r₄ ∩ l₁ === nothing # CASE 4 parallel
  @test intersection(l₁, r₄) |> type === NotIntersecting
  @test l₁ ∩ r₅ == r₅ ∩ l₁ === nothing # CASE 4 no intersection
  @test intersection(l₁, r₅) |> type === NotIntersecting
  @test l₁ ∩ r₆ == r₆ ∩ l₁ === nothing # CASE 4 no intersection
  @test intersection(l₁, r₆) |> type === NotIntersecting

  # Ray-Box intersection
  r = Ray(cart(0, 0, 0), vector(1, 1, 1))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(r, b) |> type == Crossing
  @test r ∩ b == Segment(cart(0, 0, 0), cart(1, 1, 1))

  r = Ray(cart(-0.5, 0, 0), vector(1.0, 1.0, 1.0))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(r, b) |> type == Crossing
  @test r ∩ b == Segment(cart(0.0, 0.5, 0.5), cart(0.5, 1.0, 1.0))

  r = Ray(cart(3.0, 0.0, 0.5), vector(-1.0, 1.0, 0.0))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(r, b) |> type == NotIntersecting

  r = Ray(cart(2.0, 0.0, 0.5), vector(-1.0, 1.0, 0.0))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(r, b) |> type == Touching
  @test r ∩ b == cart(1.0, 1.0, 0.5)

  # the ray on a face of the box, got NaN in calculation
  r = Ray(cart(1.5, 0.0, 0.0), vector(-1.0, 1.0, 0.0))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(r, b) |> type == Crossing
  @test r ∩ b == Segment(cart(1.0, 0.5, 0.0), cart(0.5, 1.0, 0.0))
end

@testitem "Line booleans" setup = [Setup] begin
  # lines in 2D
  l1 = Line(cart(0, 0), cart(1, 0))
  l2 = Line(cart(-1, -1), cart(-1, 1))
  @test l1 ∩ l2 ≈ l2 ∩ l1 ≈ cart(-1, 0)

  l1 = Line(cart(0, 0), cart(1, 0))
  l2 = Line(cart(0, 1), cart(1, 1))
  @test l1 ∩ l2 === l2 ∩ l1 === nothing

  l1 = Line(cart(0, 0), cart(1, 0))
  l2 = Line(cart(1, 0), cart(2, 0))
  @test l1 == l2
  @test l1 ∩ l2 == l2 ∩ l1 == l1

  # rounding errors
  for k in 1:1000
    δ = k * Meshes.atol(T)
    lo = Line(cart(3.0, 1.0), cart(2.0, 2.0))
    lδ = Line(cart(1.5, 1.5 + δ), cart(3.0, 1.5 + δ))
    p = cart(2.5 - δ, 1.5 + δ)
    @test lo ∩ lδ ≈ lδ ∩ lo ≈ p
  end

  # lines in 3D
  # not in same plane
  l1 = Line(cart(0, 0, 0), cart(1, 0, 0))
  l2 = Line(cart(1, 1, 1), cart(1, 2, 1))
  @test l1 ∩ l2 == l2 ∩ l1 === nothing

  # in same plane but parallel
  l1 = Line(cart(0, 0, 0), cart(1, 0, 0))
  l2 = Line(cart(0, 1, 1), cart(1, 1, 1))
  @test l1 ∩ l2 == l2 ∩ l1 === nothing

  # in same plane and colinear
  l1 = Line(cart(0, 0, 0), cart(1, 0, 0))
  l2 = Line(cart(2, 0, 0), cart(3, 0, 0))
  @test l1 ∩ l2 == l2 ∩ l1 == l1

  # crossing in one point
  l1 = Line(cart(1, 2, 3), cart(2, 1, 0))
  l2 = Line(cart(1, 2, 3), cart(1, 1, 1))
  @test l1 ∩ l2 ≈ l2 ∩ l1 ≈ cart(1, 2, 3)

  # https://github.com/JuliaGeometry/Meshes.jl/issues/1218
  if T === Float64
    p1 = cart(387843.1300172474, 7.648008470021072e6)
    p2 = cart(387526.44396928686, 7.647621555327687e6)
    p3 = cart(387732.29, 7.64787305e6)
    p4 = cart(387676.87, 7.64780534e6)
    l1 = Line(p1, p2)
    l2 = Line(p3, p4)
    @test l1 ∩ l2 == l2 ∩ l1 == l1
  end

  # type stability tests
  l1 = Line(cart(0, 0), cart(1, 0))
  l2 = Line(cart(-1, -1), cart(-1, 1))
  @inferred someornone(l1, l2)

  # Line-Box intersection
  l = Line(cart(0, 0, 0), cart(1, 1, 1))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(l, b) |> type == Crossing
  @test l ∩ b == Segment(cart(0, 0, 0), cart(1, 1, 1))

  l = Line(cart(-0.5, 0.0, 0.0), cart(0.5, 1.0, 1.0))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(l, b) |> type == Crossing
  @test l ∩ b == Segment(cart(0.0, 0.5, 0.5), cart(0.5, 1.0, 1.0))

  l = Line(cart(3.0, 0.0, 0.5), cart(2.0, 1.0, 0.5))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(l, b) |> type == NotIntersecting

  l = Line(cart(2.0, 0.0, 0.5), cart(1.0, 1.0, 0.5))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(l, b) |> type == Touching
  @test l ∩ b == cart(1.0, 1.0, 0.5)

  # the line on a face of the box, got NaN in calculation
  l = Line(cart(1.5, 0.0, 0.0), cart(0.5, 1.0, 0.0))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  @test intersection(l, b) |> type == Crossing
  @test l ∩ b == Segment(cart(1.0, 0.5, 0.0), cart(0.5, 1.0, 0.0))

  # https://github.com/JuliaGeometry/Meshes.jl/issues/1101
  l = Line(cart(0, 0), cart(1, 1))
  b = Box(cart(0, 0), cart(1, 1))
  @test l ∩ b == Segment(cart(0, 0), cart(1, 1))
  @test intersects(l, b)
  @test intersects(b, l)
end

@testitem "Chain booleans" setup = [Setup] begin
  # https://github.com/JuliaGeometry/Meshes.jl/issues/644
  r = Rope(cart(0, 0), cart(1, 1))
  @test r ∩ r == Segment(cart(0, 0), cart(1, 1))
  @inferred someornone(r, r)

  # chain crosses polygon
  r = Rope([cart(-1, 2), cart(2, 2), cart(5, 2)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Intersecting
  @test r ∩ p ≈ p ∩ r ≈ Rope([cart(0, 2), cart(2, 2), cart(4, 2)])

  # chain crosses polygon
  r = Ring([cart(-1, 1), cart(2, 1), cart(2, 3), cart(-1, 3)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Intersecting
  @test r ∩ p ≈ p ∩ r ≈ Rope([cart(0, 1), cart(2, 1), cart(2, 3), cart(0, 3)])

  # one segment inside, others outside
  r = Rope([cart(-1, 2), cart(1, 2), cart(3, 2), cart(5, 2)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Intersecting
  @test r ∩ p ≈ p ∩ r ≈ Rope([cart(0, 2), cart(1, 2), cart(3, 2), cart(4, 2)])

  # chain entirely inside polygon
  r = Rope([cart(1, 1), cart(2, 2), cart(3, 1)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Intersecting
  @test r ∩ p ≈ p ∩ r ≈ r

  # chain entirely inside polygon
  r = Ring([cart(1, 1), cart(3, 1), cart(3, 3), cart(1, 3)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Intersecting
  @test r ∩ p ≈ p ∩ r ≈ Ring([cart(3, 1), cart(3, 3), cart(1, 3), cart(1, 1)])

  # mixed touching and intersecting
  r = Rope([cart(-1, 0), cart(0, 0), cart(2, 2), cart(5, 2)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Intersecting
  @test r ∩ p ≈ p ∩ r ≈ Rope([cart(0, 0), cart(2, 2), cart(4, 2)])

  # chain touching polygon
  r = Ring([cart(-1, 0), cart(2, 0), cart(2, -2), cart(-1, -2)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Intersecting
  @test r ∩ p ≈ p ∩ r ≈ Segment(cart(0, 0), cart(2, 0))

  # chain vertex touches polygon edge
  r = Rope([cart(-2, 2), cart(0, 2), cart(-2, 3)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Touching
  @test r ∩ p ≈ p ∩ r ≈ cart(0, 2)

  # chain vertex touches polygon vertex
  r = Rope([cart(-2, -1), cart(0, 0), cart(-1, -2)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Touching
  @test r ∩ p ≈ p ∩ r ≈ cart(0, 0)

  # chain vertex touches polygon vertex
  r = Ring([cart(-2, -2), cart(0, 0), cart(-2, 2), cart(-3, 0)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Touching
  @test r ∩ p ≈ p ∩ r ≈ cart(0, 0)

  # multiple isolated touches
  r = Rope([cart(-1, 1), cart(0, 1), cart(-1, 2), cart(0, 3), cart(-1, 3)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Touching
  @test r ∩ p ≈ p ∩ r ≈ Multi([cart(0, 1), cart(0, 3)])

  # mixture of EdgeTouching and CornerTouching
  # should still collapse to Touching at the Rope-Polygon level
  r = Rope([cart(-1, 2), cart(0, 2), cart(-1, 1), cart(0, 0), cart(-1, -1)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == Touching
  @test r ∩ p ≈ p ∩ r ≈ Multi([cart(0, 2), cart(0, 0)])

  # chain overlaps polygon boundary
  r = Rope([cart(-1, 0), cart(2, 0), cart(5, 0)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == EdgeTouching
  @test r ∩ p ≈ p ∩ r ≈ Rope([cart(0, 0), cart(2, 0), cart(4, 0)])

  # chain completely outside polygon
  r = Rope([cart(-3, 1), cart(-2, 2), cart(-1, 3)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == NotIntersecting
  @test r ∩ p === p ∩ r === nothing

  # chain completely outside polygon
  r = Ring([cart(-3, -3), cart(-1, -3), cart(-1, -1), cart(-3, -1)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == NotIntersecting
  @test r ∩ p === p ∩ r === nothing

  # bounding boxes overlap but geometries don't
  r = Rope([cart(-1, 3.5), cart(1, 5), cart(3, 5)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test intersection(r, p) |> type == NotIntersecting
  @test r ∩ p === p ∩ r === nothing

  # type stability
  r₁ = Ring([cart(-3, -3), cart(-1, -3), cart(-1, -1), cart(-3, -1)])
  r₂ = Rope([cart(-1, 3.5), cart(1, 5), cart(3, 5)])
  p = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @inferred someornone(r₁, p)
  @inferred someornone(r₂, p)
end

@testitem "Plane booleans" setup = [Setup] begin
  # ---------
  # SEGMENTS
  # ---------

  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))

  # intersecting segment and plane
  s = Segment(cart(0, 0, 0), cart(0, 2, 2))
  @test intersection(s, p) |> type == Crossing
  @test s ∩ p == cart(0, 1, 1)

  # intersecting segment and plane with λ ≈ 0
  s = Segment(cart(0, 0, 1), cart(0, 2, 2))
  @test intersection(s, p) |> type == Touching
  @test s ∩ p == cart(0, 0, 1)

  # intersecting segment and plane with λ ≈ 1
  s = Segment(cart(0, 0, 2), cart(0, 2, 1))
  @test intersection(s, p) |> type == Touching
  @test s ∩ p == cart(0, 2, 1)

  # segment contained within plane
  s = Segment(cart(0, 0, 1), cart(0, -2, 1))
  @test intersection(s, p) |> type == Overlapping
  @test s ∩ p == s

  # segment below plane, non-intersecting
  s = Segment(cart(0, 0, 0), cart(0, -2, -2))
  @test intersection(s, p) |> type == NotIntersecting
  @test isnothing(s ∩ p)

  # segment parallel to plane, offset, non-intersecting
  s = Segment(cart(0, 0, -1), cart(0, -2, -1))
  @test intersection(s, p) |> type == NotIntersecting
  @test isnothing(s ∩ p)

  # plane as first argument
  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))
  s = Segment(cart(0, 0, 0), cart(0, 2, 2))
  @test intersection(p, s) |> type == Crossing
  @test s ∩ p == p ∩ s == cart(0, 1, 1)

  # type stability tests
  s = Segment(cart(0, 0, 0), cart(0, 2, 2))
  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))
  @inferred someornone(s, p)

  # -----
  # RAYS
  # -----

  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))

  # intersecting ray and plane
  r = Ray(cart(0, 0, 0), vector(0, 2, 2))
  @test intersection(r, p) |> type == Crossing
  @test r ∩ p == cart(0, 1, 1)

  # intersecting ray and plane with λ ≈ 0
  r = Ray(cart(0, 0, 1), vector(0, 2, 1))
  @test intersection(r, p) |> type == Touching
  @test r ∩ p == cart(0, 0, 1)

  # intersecting ray and plane with λ ≈ 1 (only case where Ray different to Segment)
  r = Ray(cart(0, 0, 2), vector(0, 2, -1))
  @test intersection(r, p) |> type == Crossing
  @test r ∩ p == cart(0, 2, 1)

  # ray contained within plane
  r = Ray(cart(0, 0, 1), vector(0, -2, 0))
  @test intersection(r, p) |> type == Overlapping
  @test r ∩ p == r

  # ray below plane, non-intersecting
  r = Ray(cart(0, 0, 0), vector(0, -2, -2))
  @test intersection(r, p) |> type == NotIntersecting
  @test isnothing(r ∩ p)

  # ray parallel to plane, offset, non-intersecting
  r = Ray(cart(0, 0, -1), vector(0, -2, 0))
  @test intersection(r, p) |> type == NotIntersecting
  @test isnothing(r ∩ p)

  # plane as first argument
  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))
  r = Ray(cart(0, 0, 0), vector(0, 2, 2))
  @test intersection(p, r) |> type == Crossing
  @test r ∩ p == p ∩ r == cart(0, 1, 1)

  # ------
  # LINES
  # ------

  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))

  # intersecting line and plane
  l = Line(cart(0, 0, 0), cart(0, 2, 2))
  @test intersection(l, p) |> type == Crossing
  @test l ∩ p == cart(0, 1, 1)

  # intersecting line and plane with λ ≈ 0
  l = Line(cart(0, 0, 1), cart(0, 2, 2))
  @test intersection(l, p) |> type == Crossing
  @test l ∩ p == cart(0, 0, 1)

  # intersecting line and plane with λ ≈ 1
  l = Line(cart(0, 0, 2), cart(0, 2, 1))
  @test intersection(l, p) |> type == Crossing
  @test l ∩ p == cart(0, 2, 1)

  # line contained within plane
  l = Line(cart(0, 0, 1), cart(0, -2, 1))
  @test intersection(l, p) |> type == Overlapping
  @test l ∩ p == l

  # line below plane, non-intersecting
  l = Line(cart(0, 0, 0), cart(0, -2, -2))
  @test intersection(l, p) |> type == Crossing
  @test l ∩ p == cart(0, 1, 1)

  # line parallel to plane, offset, non-intersecting
  l = Line(cart(0, 0, -1), cart(0, -2, -1))
  @test intersection(l, p) |> type == NotIntersecting
  @test isnothing(l ∩ p)

  # plane as first argument
  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))
  l = Line(cart(0, 0, 0), cart(0, 2, 2))
  @test intersection(p, l) |> type == Crossing
  @test l ∩ p == p ∩ l == cart(0, 1, 1)

  # type stability tests
  l = Line(cart(0, 0, 0), cart(0, 2, 2))
  p = Plane(cart(0, 0, 1), vector(1, 0, 0), vector(0, 1, 0))
  @inferred someornone(l, p)

  # ------
  # PLANES
  # ------

  p1 = Plane(cart(0, 0, 0), vector(0, 0, 1))

  # p1 parallel to p2
  p2 = Plane(cart(0, 0, 1), vector(0, 0, 1))
  @test intersection(p1, p2) |> type == NotIntersecting
  @test isnothing(p1 ∩ p2)

  # p1 intersects p2
  p2 = Plane(cart(0, 0, 1), vector(1 / sqrt(2), 0, 1 / sqrt(2)))
  @test intersection(p1, p2) |> type == Intersecting
  @test p1 ∩ p2 == Line(cart(1, 0, 0), cart(1, 1, 0))

  # CRS propagation
  c1 = Cartesian{WGS84Latest}(T(0), T(0), T(0))
  c2 = Cartesian{WGS84Latest}(T(0), T(0), T(1))
  p1 = Plane(Point(c1), vector(0, 0, 1))
  p2 = Plane(Point(c2), vector(1 / sqrt(2), 0, 1 / sqrt(2)))
  @test crs(p1 ∩ p2) === crs(p1)
end

@testitem "Box booleans" setup = [Setup] begin
  b1 = Box(cart(0, 0), cart(1, 1))
  b2 = Box(cart(0.5, 0.5), cart(2, 2))
  b3 = Box(cart(2, 2), cart(3, 3))
  b4 = Box(cart(1, 1), cart(2, 2))
  b5 = Box(cart(1.0, 0.5), cart(2, 2))
  b6 = Box(cart(0, 2), cart(1, 3))
  b7 = Box(cart(0, 1), cart(1, 2))
  b8 = Box(cart(0, -1), cart(1, 0))
  b9 = Box(cart(1, 0), cart(2, 1))
  b10 = Box(cart(-1, 0), cart(0, 1))
  b11 = Box(cart(100, 0.5), cart(100, 0.5))
  @test intersection(b1, b2) |> type == Overlapping
  @test b1 ∩ b2 == Box(cart(0.5, 0.5), cart(1, 1))
  @test intersection(b1, b3) |> type == NotIntersecting
  @test isnothing(b1 ∩ b3)
  @test intersection(b1, b4) |> type == CornerTouching
  @test b1 ∩ b4 == cart(1, 1)
  @test intersection(b1, b5) |> type == Touching
  @test b1 ∩ b5 == Box(cart(1.0, 0.5), cart(1, 1))
  @test intersection(b1, b6) |> type == NotIntersecting
  @test isnothing(b1 ∩ b6)
  @test intersection(b1, b7) |> type == Touching
  @test b1 ∩ b7 == Box(cart(0, 1), cart(1, 1))
  @test intersection(b1, b8) |> type == Touching
  @test b1 ∩ b8 == Box(cart(0, 0), cart(1, 0))
  @test intersection(b1, b9) |> type == Touching
  @test b1 ∩ b9 == Box(cart(1, 0), cart(1, 1))
  @test intersection(b1, b10) |> type == Touching
  @test b1 ∩ b10 == Box(cart(0, 0), cart(0, 1))
  @test intersection(b1, b11) |> type == NotIntersecting # see PR #1452
  @test isnothing(b1 ∩ b11)

  # more touching examples
  b1 = Box(cart(0, 0), cart(1, 1))
  b2 = Box(cart(1.0, 0.5), cart(2, 1))
  b3 = Box(cart(-1, 0), cart(0.0, 0.5))
  b4 = Box(cart(0, 1), cart(0.5, 2.0))
  b5 = Box(cart(0.5, -1.0), cart(1, 0))
  @test intersection(b1, b2) |> type == Touching
  @test b1 ∩ b2 == Box(cart(1.0, 0.5), cart(1, 1))
  @test intersection(b1, b3) |> type == Touching
  @test b1 ∩ b3 == Box(cart(0.0, 0.0), cart(0.0, 0.5))
  @test intersection(b1, b4) |> type == Touching
  @test b1 ∩ b4 == Box(cart(0.0, 1.0), cart(0.5, 1.0))
  @test intersection(b1, b5) |> type == Touching
  @test b1 ∩ b5 == Box(cart(0.5, 0.0), cart(1.0, 0.0))

  # tricky examples with degenerate boxes
  b1 = Box(cart(0, 0, 0), cart(2, 2, 0))
  b2 = Box(cart(3, 0, 0), cart(5, 2, 0))
  b3 = Box(cart(1, 0, 0), cart(3, 2, 0))
  @test intersection(b1, b2) |> type == NotIntersecting
  @test isnothing(b1 ∩ b2)
  @test intersection(b1, b3) |> type == Touching
  @test b1 ∩ b3 == Box(cart(1, 0, 0), cart(2, 2, 0))

  # different units
  b1 = Box((T(0) * u"cm", T(0) * u"cm"), (T(100) * u"cm", T(100) * u"cm"))
  b2 = Box((T(500) * u"mm", T(500) * u"mm"), (T(2000) * u"mm", T(2000) * u"mm"))
  @test intersection(b1, b2) |> type == Overlapping
  @test unit(Meshes.lentype(b1 ∩ b2)) == u"m"
  @test b1 ∩ b2 == Box(cart(0.5, 0.5), cart(1, 1))

  # type stability tests
  b1 = Box(cart(0, 0), cart(1, 1))
  b2 = Box(cart(0.5, 0.5), cart(2, 2))
  @inferred someornone(b1, b2)
  b1 = Box((T(0) * u"cm", T(0) * u"cm"), (T(100) * u"cm", T(100) * u"cm"))
  b2 = Box((T(500) * u"mm", T(500) * u"mm"), (T(2000) * u"mm", T(2000) * u"mm"))
  @inferred someornone(b1, b2)

  # CRS propagation
  b1 = Box(merc(0, 0), merc(1, 1))
  b2 = Box(merc(0.5, 0.5), merc(2, 2))
  @test crs(b1 ∩ b2) === crs(b1)

  # LatLon boxes
  b1 = Box(latlon(-10, 170), latlon(10, -170))
  b2 = Box(latlon(-5, 175), latlon(5, -175))
  @test intersection(b1, b2) |> type == Overlapping
  @test b1 ∩ b2 == b2 ∩ b1 == Box(latlon(-5, 175), latlon(5, -175))

  b1 = Box(latlon(-10, 170), latlon(10, -170))
  b2 = Box(latlon(-5, 160), latlon(5, 175))
  @test intersection(b1, b2) |> type == Overlapping
  @test b1 ∩ b2 == b2 ∩ b1 == Box(latlon(-5, 170), latlon(5, 175))

  b1 = Box(latlon(-10, 170), latlon(10, -170))
  b2 = Box(latlon(-5, -175), latlon(5, -160))
  @test intersection(b1, b2) |> type == Overlapping
  @test b1 ∩ b2 == b2 ∩ b1 == Box(latlon(-5, -175), latlon(5, -170))

  b1 = Box(latlon(-10, 170), latlon(10, -170))
  b2 = Box(latlon(-5, -160), latlon(5, 160))
  @test intersection(b1, b2) |> type == NotIntersecting
  @test b1 ∩ b2 === b2 ∩ b1 === nothing

  b1 = Box(latlon(-10, 170), latlon(10, -170))
  b2 = Box(latlon(-5, 160), latlon(5, 170))
  @test intersection(b1, b2) |> type == Touching
  @test b1 ∩ b2 == b2 ∩ b1 == Box(latlon(-5, 170), latlon(5, 170))

  b1 = Box(latlon(-10, 170), latlon(10, -170))
  b2 = Box(latlon(10, 160), latlon(20, 170))
  @test intersection(b1, b2) |> type == CornerTouching
  @test b1 ∩ b2 == b2 ∩ b1 == latlon(10, 170)

  b1 = Box(latlon(-10, 170), latlon(10, 180))
  b2 = Box(latlon(-5, -180), latlon(5, -170))
  @test intersection(b1, b2) |> type == Touching
  @test b1 ∩ b2 == b2 ∩ b1 == Box(latlon(-5, 180), latlon(5, 180))

  b1 = Box(latlon(-10, 180), latlon(10, -180))
  b2 = Box(latlon(10, 180), latlon(20, -180))
  @test intersection(b1, b2) |> type == CornerTouching
  @test b1 ∩ b2 == b2 ∩ b1 == latlon(10, 180)

  b1 = Box(latlon(-10, -150), latlon(10, 150))
  b2 = Box(latlon(-5, 30), latlon(5, -30))
  @test intersection(b1, b2) |> type == Overlapping
  @test b1 ∩ b2 == b2 ∩ b1 == Multi([Box(latlon(-5, -150), latlon(5, -30)), Box(latlon(-5, 30), latlon(5, 150))])

  # Box-Box sharing an edge
  b1 = Box(cart(0, 0), cart(1, 1))
  b2 = Box(cart(1, 0), cart(2, 1))
  @test b1 ∪ b2 == Pgon(cart.([(0, 1), (0, 0), (2, 0), (2, 1)]))

  # Box-Ball
  box = Box(cart(0, 0), cart(1, 1))
  ball = Ball(cart(1, 1), T(1))
  @test intersection(box, ball) |> type == Intersecting
  @test box ∩ ball == ball ∩ box
  @test area(box ∩ ball) ≈ T(π / 4) * u"m^2" atol=1e-2u"m^2"
  @test box ∪ ball == ball ∪ box
  @test area(box ∪ ball) ≈ area(box) + area(ball) - area(box ∩ ball) atol=1e-2u"m^2"
  @test area(setdiff(box, ball)) ≈ area(box) - area(box ∩ ball)
  @test area(setdiff(ball, box)) ≈ area(ball) - area(box ∩ ball) atol=1e-2u"m^2"

  # Box-Polygon
  box = Box(cart(0, 0), cart(1, 1))
  poly = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  @test intersection(box, poly) |> type == Intersecting
  @test box ∩ poly == poly ∩ box == poly
  @test box ∪ poly == poly ∪ box == poly
  @test area(box ∪ poly) ≈ area(poly)
  @test isnothing(setdiff(box, poly))
  @test isnothing(setdiff(poly, box))

  # Box-MultiPolygon
  box = Box(cart(0.5, 0.5), cart(3.5, 0.8))
  sq1 = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  sq2 = Pgon(cart(3, 0), cart(4, 0), cart(4, 1), cart(3, 1))
  multi = Multi([sq1, sq2])
  @test area(box ∪ multi) == area(multi ∪ box)
  @test area(box ∩ multi) ≈ T(0.3) * u"m^2"
  @test area(box ∪ multi) ≈ area(box) + area(multi) - area(box ∩ multi)
  @test area(setdiff(box, multi)) ≈ area(box) - area(box ∩ multi)
  @test area(setdiff(multi, box)) ≈ area(multi) - area(box ∩ multi)
end

@testitem "Ball booleans" setup = [Setup] begin
  b1 = Ball(cart(0, 0), T(1))
  b2 = Ball(cart(1, 1), T(1))
  @test intersection(b1, b1) |> type == Intersecting
  @test intersection(b2, b2) |> type == Intersecting
  @test b1 ∩ b1 == b1 ∪ b1
  @test isnothing(setdiff(b1, b1))
  @test intersection(b1, b2) |> type == Intersecting
  @test area(b1 ∩ b2) ≈ T(0.5666656645309782) * u"m^2"
  @test area(b1 ∪ b2) ≈ area(b1) + area(b2) - area(b1 ∩ b2) atol=1e-1u"m^2"
  @test area(setdiff(b1, b2)) ≈ area(b1) - area(b1 ∩ b2) atol=1e-2u"m^2"
  @test area(setdiff(b2, b1)) ≈ area(b2) - area(b1 ∩ b2) atol=1e-2u"m^2"

  # Ball-Polygon
  ball = Ball(cart(0, 0), T(1))
  poly = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  @test intersection(ball, poly) |> type == Intersecting
  @test area(ball ∩ poly) ≈ T(π / 4) * u"m^2" atol=1e-2u"m^2"
  @test area(ball ∪ poly) ≈ area(ball) + area(poly) - area(ball ∩ poly) atol=1e-2u"m^2"
  @test area(setdiff(ball, poly)) ≈ area(ball) - area(ball ∩ poly) atol=1e-2u"m^2"
  @test area(setdiff(poly, ball)) ≈ area(poly) - area(ball ∩ poly) atol=1e-2u"m^2"

  # Ball-MultiPolygon
  ball = Ball(cart(0, 0), T(1))
  sq1 = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  sq2 = Pgon(cart(3, 0), cart(4, 0), cart(4, 1), cart(3, 1))
  multi = Multi([sq1, sq2])
  @test area(multi ∪ ball) ≈ area(ball ∪ multi)
  @test area(ball ∪ multi) ≈ area(ball) + area(multi) - area(ball ∩ multi) atol=1e-2u"m^2"
  @test area(setdiff(ball, multi)) ≈ area(ball) - area(ball ∩ multi) atol=1e-2u"m^2"
  @test area(setdiff(multi, ball)) ≈ area(multi) - area(ball ∩ multi) atol=1e-2u"m^2"
end

@testitem "Triangle booleans" setup = [Setup] begin
  # utility to reverse segments, to more fully
  # test branches in the intersection algorithm
  reverse_segment(s) = Segment(vertices(s)[2], vertices(s)[1])

  # intersections with triangle lying in XY plane
  t = Triangle(cart(0, 0, 0), cart(1, 0, 0), cart(0, 1, 0))

  # intersects through t
  s = Segment(cart(0.2, 0.2, 1.0), cart(0.2, 0.2, -1.0))
  @test intersection(s, t) |> type == Intersecting
  @test s ∩ t == cart(0.2, 0.2, 0.0)

  # intersects at a vertex of t
  s = Segment(cart(0.0, 0.0, 1.0), cart(0.0, 0.0, -1.0))
  @test intersection(s, t) |> type == Intersecting
  @test s ∩ t == cart(0.0, 0.0, 0.0)

  # normal to, doesn't intersect with t
  s = Segment(cart(0.9, 0.9, 1.0), cart(0.9, 0.9, -1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # coplanar, doesn't intersect with t
  s = Segment(cart(-0.2, -0.2, 0.0), cart(1.2, -0.2, 0.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # parallel, above, doesn't intersect with t
  s = Segment(cart(-0.2, 0.2, 1.0), cart(1.2, 0.2, 1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # parallel, below, doesn't intersect with t
  s = Segment(cart(-0.2, 0.2, -1.0), cart(1.2, 0.2, -1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # coplanar, within bounding box of t, no intersection
  s = Segment(cart(0.7, 0.8, 0.0), cart(0.8, 0.7, 0.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # segment above and to right of t, no intersection
  s = Segment(cart(1.0, 1.0, 0.0), cart(1.0, 1.0, 1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # segment below t, no intersection
  s = Segment(cart(0.5, -1.0, 0.0), cart(0.5, -1.0, 1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # segment left of t, no intersection
  s = Segment(cart(-1.0, 0.5, 0.0), cart(-1.0, 0.5, 1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # segment above and to right of t, no intersection
  s = Segment(cart(1.0, 1.0, 0.0), cart(1.0, 1.0, -1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)
  @test intersection(reverse_segment(s), t) |> type == NotIntersecting
  @test isnothing(reverse_segment(s) ∩ t)

  # segment below t, no intersection
  s = Segment(cart(0.5, -1.0, 0.0), cart(0.5, -1.0, -1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)
  @test intersection(reverse_segment(s), t) |> type == NotIntersecting
  @test isnothing(reverse_segment(s) ∩ t)

  # segment left of t, no intersection
  s = Segment(cart(-1.0, 0.5, 0.0), cart(-1.0, 0.5, -1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)
  @test intersection(reverse_segment(s), t) |> type == NotIntersecting
  @test isnothing(reverse_segment(s) ∩ t)

  # segment above and to right of t, no intersection
  s = Segment(cart(1.0, 1.0, 1.0), cart(1.0, 1.0, 0.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # segment below t, no intersection
  s = Segment(cart(0.5, -1.0, 1.0), cart(0.5, -1.0, 0.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # segment left of t, no intersection
  s = Segment(cart(-1.0, 0.5, 1.0), cart(-1.0, 0.5, 0.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # intersections with an inclined inclined triangle t
  t = Triangle(cart(0, 0, 0), cart(2, 0, 0), cart(0, 2, 2))

  # doesn't reach t, no intersection
  s = Segment(cart(0.5, 0.5, 1.9), cart(0.5, 0.5, 1.8))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # parallel, offset from t, no intersection
  s = Segment(cart(0.0, 0.5, 1.0), cart(1.0, 0.5, 1.0))
  @test intersection(s, t) |> type == NotIntersecting
  @test isnothing(s ∩ t)

  # triangle as first argument
  t = Triangle(cart(0, 0, 0), cart(1, 0, 0), cart(0, 1, 0))
  s = Segment(cart(0.2, 0.2, 1.0), cart(0.2, 0.2, -1.0))
  @test intersection(t, s) |> type == Intersecting
  @test s ∩ t == t ∩ s == cart(0.2, 0.2, 0.0)

  # type stability tests
  s = Segment(cart(0.2, 0.2, 1.0), cart(0.2, 0.2, -1.0))
  t = Triangle(cart(0, 0, 0), cart(1, 0, 0), cart(0, 1, 0))
  @inferred someornone(s, t)

  # https://github.com/JuliaGeometry/Meshes.jl/issues/728
  s = Segment(cart(0.5, 0.5, 0.0), cart(0.5, 0.5, 2.0))
  t = Triangle(cart(1.0, 0.0, 0.0), cart(0.0, 1.0, 0.0), cart(0.0, 0.0, 1.0))
  @test intersection(s, t) |> type == Intersecting
  @test s ∩ t == t ∩ s == cart(0.5, 0.5, 0.0)
  s = Segment(cart(0.5, 0.5, 2.0), cart(0.5, 0.5, 0.0))
  @test intersection(s, t) |> type == Intersecting
  @test s ∩ t == t ∩ s == cart(0.5, 0.5, 0.0)

  # Intersection for a triangle and a ray
  t = Triangle(cart(0, 0, 0), cart(1, 0, 0), cart(0, 1, 0))

  # intersects through t
  r = Ray(cart(0.2, 0.2, 1.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == Crossing
  @test r ∩ t == cart(0.2, 0.2, 0.0)
  # origin of ray intersects with middle of triangle
  r = Ray(cart(0.2, 0.2, 0.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == Touching
  @test r ∩ t == cart(0.2, 0.2, 0.0)
  # Special case: the direction vector is not long enough to cross triangle
  r = Ray(cart(0.2, 0.2, 1.0), vector(0.0, 0.0, -0.00001))
  @test intersection(r, t) |> type == Crossing
  @test norm((r ∩ t) - cart(0.2, 0.2, 0.0)) < 1000 * Meshes.atol(ℳ)
  # Special case: reverse direction vector should not hit the triangle
  r = Ray(cart(0.2, 0.2, 1.0), vector(0.0, 0.0, 1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # intersects at a vertex of t
  r = Ray(cart(0.0, 0.0, 1.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == CornerCrossing
  @test r ∩ t ≈ cart(0.0, 0.0, 0.0)

  # normal to, doesn't intersect with t
  r = Ray(cart(0.9, 0.9, 1.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # coplanar, doesn't intersect with t
  r = Ray(cart(-0.2, -0.2, 0.0), vector(1.0, 0.0, 0.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # parallel, above, doesn't intersect with t
  r = Ray(cart(-0.2, 0.2, 1.0), vector(1.0, 0.0, 0.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # parallel, below, doesn't intersect with t
  r = Ray(cart(-0.2, 0.2, -1.0), vector(1.0, 0.0, 0.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # coplanar, within bounding box of t, no intersection
  r = Ray(cart(0.7, 0.8, 0.0), vector(1.0, -1.0, 0.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray above and to right of t, no intersection
  r = Ray(cart(1.0, 1.0, 0.0), vector(0.0, 0.0, 1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray below t, no intersection
  r = Ray(cart(0.5, -1.0, 0.0), vector(0.0, 0.0, 1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray left of t, no intersection
  r = Ray(cart(-1.0, 0.5, 0.0), vector(0.0, 0.0, 1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray above and to right of t, no intersection
  r = Ray(cart(1.0, 1.0, 0.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray below t, no intersection
  r = Ray(cart(0.5, -1.0, 0.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray left of t, no intersection
  r = Ray(cart(-1.0, 0.5, 0.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray above and to right of t, no intersection
  r = Ray(cart(1.0, 1.0, 1.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray below t, no intersection
  r = Ray(cart(0.5, -1.0, 1.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # ray left of t, no intersection
  r = Ray(cart(-1.0, 0.5, 1.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # intersections with an inclined inclined triangle t
  t = Triangle(cart(0, 0, 0), cart(2, 0, 0), cart(0, 2, 2))

  # doesn't reach t, but a ray can hit the triangle
  r = Ray(cart(0.5, 0.5, 1.9), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == Crossing
  @test r ∩ t ≈ cart(0.5, 0.5, 0.5)

  # parallel, offset from t, no intersection
  r = Ray(cart(0.0, 0.5, 1.0), vector(1.0, 0.0, 0.0))
  @test intersection(r, t) |> type == NotIntersecting
  @test isnothing(r ∩ t)

  # origin of ray intersects with vertex of triangle
  r = Ray(cart(0.0, 0.0, 0.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == CornerTouching
  @test r ∩ t ≈ cart(0.0, 0.0, 0.0)

  # origin of ray intersects with edge of triangle
  r = Ray(cart(0.5, 0.0, 0.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == EdgeTouching
  @test r ∩ t ≈ cart(0.5, 0.0, 0.0)

  # ray intersects with edge of triangle
  r = Ray(cart(0.5, 0.0, 1.0), vector(0.0, 0.0, -1.0))
  @test intersection(r, t) |> type == EdgeCrossing
  @test r ∩ t ≈ cart(0.5, 0.0, 0.0)
end

@testitem "Polygon booleans" setup = [Setup] begin
  # ray <> octagon
  o = Octagon(
    cart(0.0, 0.0, 1.0),
    cart(0.5, -0.5, 0.0),
    cart(1.0, 0.0, 0.0),
    cart(1.5, 0.5, -0.5),
    cart(1.0, 1.0, 0.0),
    cart(0.5, 1.5, 0.0),
    cart(0.0, 1.0, 0.0),
    cart(-0.5, 0.5, 0.0)
  )
  r = Ray(cart(-1.0, -1.0, -1.0), vector(1.0, 1.0, 1.0))
  @test intersection(r, o) |> type == Intersecting
  @test r ∩ o == cart(0.0, 0.0, 0.0)
  r = Ray(cart(-1.0, -1.0, -1.0), vector(-1.0, -1.0, -1.0))
  @test intersection(r, o) |> type == NotIntersecting
  @test isnothing(r ∩ o)

  # triangle <> quadrangle
  t = Triangle(cart(0.9356498598903396, 6.5), cart(1.3571428571428377, 6.5), cart(1.0, 7.0))
  q = Quadrangle(cart(0.0, 0.0), cart(6.0, 0.0), cart(1.0, 7.0), cart(1.0, 6.0))
  @test intersection(t, q) |> type == Intersecting
  @test t ∩ q isa Pgon
  @test q ∩ t isa Pgon

  # triangle <> triangle
  t1 = Triangle(cart(0.0, 0.0), cart(1.0, 1.0), cart(0.0, 1.000000000000001))
  t2 = Triangle(cart(0.0, 1.0), cart(1.0, 1.000000000001), cart(0.0, 2.0))
  @test intersection(t1, t2) |> type == NotIntersecting
  @test isnothing(t1 ∩ t2)

  # triangle
  poly = Triangle(cart(6, 2), cart(3, 5), cart(0, 2))
  other = Quadrangle(cart(5, 0), cart(5, 4), cart(0, 4), cart(0, 0))
  @test intersection(poly, other) |> type == Intersecting
  @test all(vertices(poly ∩ other) .≈ [cart(5, 3), cart(4, 4), cart(2, 4), cart(0, 2), cart(5, 2)])

  # octagon
  poly = Octagon(cart(8, -2), cart(8, 5), cart(2, 5), cart(4, 3), cart(6, 3), cart(4, 1), cart(2, 1), cart(2, -2))
  other = Quadrangle(cart(5, 0), cart(5, 4), cart(0, 4), cart(0, 0))
  @test intersection(poly, other) |> type == Intersecting
  inter = poly ∩ other
  poly1, poly2 = parent(inter)
  @test inter isa Multi
  @test all(vertices(poly1) .≈ [cart(3, 4), cart(4, 3), cart(5, 3), cart(5, 4)])
  @test all(vertices(poly2) .≈ [cart(5, 2), cart(4, 1), cart(2, 1), cart(2, 0), cart(5, 0)])

  # inside
  poly = Quadrangle(cart(1, 0), cart(1, 1), cart(0, 1), cart(0, 0))
  other = Quadrangle(cart(5, 0), cart(5, 4), cart(0, 4), cart(0, 0))
  @test intersection(poly, other) |> type == Intersecting
  @test all(vertices(poly ∩ other) .≈ vertices(poly))

  # outside
  poly = Quadrangle(cart(7, 6), cart(7, 7), cart(6, 7), cart(6, 6))
  other = Quadrangle(cart(5, 0), cart(5, 4), cart(0, 4), cart(0, 0))
  @test intersection(poly, other) |> type == NotIntersecting
  @test isnothing(poly ∩ other)

  # convex and non-convex polygons
  quad = Quadrangle(cart(0, 0), cart(0.1, 0.0), cart(0.1, 0.1), cart(0.0, 0.1))
  poly = Pgon(cart(0, 0), cart(2, 0), cart(1, 1), cart(1, 0.5))
  @test intersection(quad, poly) |> type == Intersecting
  @test all(vertices(quad ∩ poly) .≈ [cart(0.1, 0), cart(0.1, 0.05), cart(0, 0)])

  # union of overlapping polygons
  q1 = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  q2 = Quadrangle(cart(2, 2), cart(6, 2), cart(6, 6), cart(2, 6))
  u = q1 ∪ q2
  @test measure(u) ≈ T(28) * u"m^2"
  @test all(
    vertices(u) .≈ [cart(2, 4), cart(0, 4), cart(0, 0), cart(4, 0), cart(4, 2), cart(6, 2), cart(6, 6), cart(2, 6)]
  )

  # difference of overlapping polygons
  q1 = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  q2 = Quadrangle(cart(2, 2), cart(6, 2), cart(6, 6), cart(2, 6))
  d1 = setdiff(q1, q2)
  d2 = setdiff(q2, q1)
  @test measure(d1) ≈ T(12) * u"m^2"
  @test measure(d2) ≈ T(12) * u"m^2"
  @test all(vertices(d1) .≈ [cart(2, 4), cart(0, 4), cart(0, 0), cart(4, 0), cart(4, 2), cart(2, 2)])

  # non-convex polygons
  p1 = Pgon(cart.([(0, 0), (4, 0), (4, 1), (1, 1), (1, 4), (0, 4)]))
  p2 = Pgon(cart.([(0, 0), (4, 0), (4, 4), (3, 4), (3, 1), (0, 1)]))
  @test measure(p1 ∪ p2) ≈ T(10) * u"m^2"
  @test measure(setdiff(p1, p2)) ≈ T(3) * u"m^2"

  # polygon inside the other one
  q1 = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  q2 = Quadrangle(cart(1, 1), cart(3, 1), cart(3, 3), cart(1, 3))
  u = q1 ∪ q2
  d = setdiff(q1, q2)
  @test measure(u) ≈ T(16) * u"m^2"
  @test length(rings(u)) == 1
  @test measure(d) ≈ T(12) * u"m^2"
  @test length(rings(d)) == 2

  # difference preserves the holes of the input polygon
  p1 = Pgon([cart.([(8, 0), (4, 8), (2, 8), (-2, 0), (0, 0), (1, 2), (5, 2), (6, 0)]), cart.([(4, 4), (2, 4), (3, 6)])])
  p2 = Pgon(cart.([(0, 1), (6, 1), (6, 7), (4, 7), (4, 3), (2, 3), (2, 7), (0, 7)]))
  d = setdiff(p1, p2)
  @test measure(d) ≈ T(17) * u"m^2"
  @test sum(p -> length(rings(p)), parent(d)) == 4

  # difference preserves a hole whose vertices lie on the outer ring
  p1 = Pgon([cart.([(0, 0), (10, 0), (10, 10), (0, 10)]), cart.([(0, 5), (10, 5), (5, 0)])])
  p2 = Pgon(cart.([(50, 50), (52, 50), (52, 52), (50, 52)]))
  d = setdiff(p1, p2)
  @test p1 == d
  @test measure(d) ≈ T(75) * u"m^2"
  @test length(rings(d)) == 2

  # vertex of the other polygon on both the outer ring and a hole
  p = Pgon([cart.([(0, 0), (3, 0), (3, 3), (0, 3)]), cart.([(0, 0), (0, 1), (1, 1), (1, 0)])])
  q = Pgon(cart.([(0, 1), (1, 1), (1, 2), (0, 2)]))
  @test p ∩ q == q ∩ p == q
  @test p ∪ q == q ∪ p == p
  @test setdiff(p, q) == Pgon([
    cart.([(0, 1), (0, 0), (3, 0), (3, 3), (0, 3), (0, 2), (1, 2), (1, 1)]),
    cart.([(0, 0), (0, 1), (1, 1), (1, 0)])
  ])

  # hole that touches the outer ring at a vertex of the other polygon
  p = Pgon([cart.([(0, 0), (4, 0), (4, 4), (0, 4)]), cart.([(2, 0), (1, 1), (2, 2), (3, 1)])])
  q = Pgon(cart.([(2, 0), (3, 0), (3, 3), (2, 3)]))
  @test measure(p ∩ q) == measure(q ∩ p) ≈ T(2) * u"m^2"
  @test p ∪ q == Pgon([cart.([(0, 0), (4, 0), (4, 4), (0, 4)]), cart.([(1, 1), (2, 2), (2, 0)])])
  @test setdiff(p, q) ==
        Pgon([cart.([(0, 0), (4, 0), (4, 4), (0, 4)]), cart.([(1, 1), (2, 2), (2, 3), (3, 3), (3, 0), (2, 0)])])

  # common edges that pass through a vertex where a hole touches the outer ring
  p = Pgon(cart.([(0, 0), (1, 0), (8, 0), (8, 3), (0, 3)]))
  q = Pgon([cart.([(-1, 0), (6, 0), (6, 6), (-1, 6)]), cart.([(1, 0), (0.5, 0.5), (1, 1), (1.5, 0.5)])])
  @test measure(p ∩ q) == measure(q ∩ p) ≈ T(17.5) * u"m^2"
  @test measure(p ∪ q) == measure(q ∪ p) ≈ T(48) * u"m^2"
  @test measure(setdiff(p, q)) ≈ T(6.5) * u"m^2"

  # polygons that share an edge
  p = Pgon(cart.([(0, 0), (1, 0), (1, 1), (0, 1)]))
  q = Pgon(cart.([(1, 0), (2, 0), (2, 1), (1, 1)]))
  @test p ∪ q ≗ q ∪ p ≗ Pgon(cart.([(0, 1), (0, 0), (2, 0), (2, 1)]))
  p = Pgon(cart.([(0, 0), (1, 0), (1, 1), (0, 1)]))
  q = Pgon(cart.([(1, 0.5), (2, 0.5), (2, 1.5), (1, 1.5)]))
  @test p ∪ q == Pgon(cart.([(1, 1), (0, 1), (0, 0), (1, 0), (1, 0.5), (2, 0.5), (2, 1.5), (1, 1.5)]))
  p = Pgon(cart.([(0, 0), (2, 0), (2, 1), (0, 1)]))
  q = Pgon(cart.([(1, 0), (2, 0), (2, 1), (1, 1)]))
  @test setdiff(p, q) == Pgon(cart.([(1, 1), (0, 1), (0, 0), (1, 0)]))
  p = Pgon(cart.([(0, 0), (3, 0), (3, 3), (2, 3), (2, 1), (1, 1), (1, 3), (0, 3)]))
  q = Pgon(cart.([(1, 2), (2, 2), (2, 3), (1, 3)]))
  @test p ∪ q == Pgon([cart.([(0, 3), (0, 0), (3, 0), (3, 3)]), cart.([(2, 2), (2, 1), (1, 1), (1, 2)])])
  p = Pgon([cart.([(0, 0), (3, 0), (3, 3), (0, 3)]), cart.([(1, 1), (1, 2), (2, 2), (2, 1)])])
  q = Pgon(cart.([(1, 1), (2, 1), (2, 1.5), (1, 1.5)]))
  @test p ∪ q == Pgon([cart.([(0, 0), (3, 0), (3, 3), (0, 3)]), cart.([(1, 1.5), (1, 2), (2, 2), (2, 1.5)])])

  # rotated polygons that share edges
  p = Pgon([cart.([(2, 1), (5, 1), (5, 4), (2, 4)]), cart.([(3, 2), (3, 3), (4, 3), (4, 2)])])
  q = Pgon(cart.([(2, 1), (4, 1), (4, 2), (2, 2)]))
  R = Rotate(Angle2d(T(π / 6)))
  @test p ∪ q == p
  @test p ∩ q == q
  @test R(p) ∪ R(q) ≈ R(p ∪ q)
  @test R(p) ∩ R(q) ≈ R(p ∩ q)
  @test setdiff(R(p), R(q)) ≈ R(setdiff(p, q))

  # rotated polygons with the same outer ring and a hole that touches it
  p = Pgon([cart.([(0, 0), (4, 0), (4, 4), (0, 4)]), cart.([(2, 0), (1, 1), (2, 2), (3, 1)])])
  q = Pgon([cart.([(0, 0), (4, 0), (4, 4), (0, 4)]), cart.([(2, 1), (1, 2), (2, 3), (3, 2)])])
  R = Rotate(Angle2d(T(2π / 3)))
  @test R(p) ∪ R(q) ≈ R(p ∪ q)
  @test R(p) ∩ R(q) ≈ R(p ∩ q)
  @test setdiff(R(p), R(q)) ≈ R(setdiff(p, q))
  @test setdiff(R(q), R(p)) ≈ R(setdiff(q, p))

  # cut that fills the gap between the outer ring and two holes
  p = Pgon([
    cart.([(0, 0), (3, 0), (3, 3), (0, 3)]),
    cart.([(1, 0), (1, 1), (2, 1), (2, 0)]),
    cart.([(0, 1), (0, 2), (1, 2), (1, 1)])
  ])
  q = Pgon(cart.([(0, 0), (1, 0), (1, 1), (0, 1)]))
  d = setdiff(p, q)
  @test measure(d) ≈ T(6) * u"m^2"
  @test cart(0.5, 0.5) ∉ d

  # disjoint polygons
  q1 = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  q2 = Quadrangle(cart(10, 10), cart(11, 10), cart(11, 11), cart(10, 11))
  u = q1 ∪ q2
  d = setdiff(q1, q2)
  @test u isa Multi
  @test measure(u) ≈ T(17) * u"m^2"
  @test measure(d) ≈ T(16) * u"m^2"

  # difference with itself
  q = Quadrangle(cart(0, 0), cart(4, 0), cart(4, 4), cart(0, 4))
  @test isnothing(setdiff(q, q))

  # rings that coincide with a ring of the other polygon
  q = Pgon(cart.([(0, 0), (4, 0), (4, 4), (0, 4)]))
  @test q ∪ q == q
  @test q ∩ q == q
  # the midpoint of an edge of this triangle does not land on the edge
  t = Pgon(cart.([(0, 0), (1, 0), (0.3, 0.7)]))
  @test t ∪ t == t
  @test t ∩ t == t
  @test isnothing(setdiff(t, t))
  poly = Pgon([cart.([(0, 0), (10, 0), (10, 10), (0, 10)]), cart.([(2, 2), (2, 8), (8, 8), (8, 2)])])
  outer = Pgon(cart.([(0, 0), (10, 0), (10, 10), (0, 10)]))
  hole = Pgon(cart.([(2, 2), (8, 2), (8, 8), (2, 8)]))
  @test setdiff(poly, hole) == poly
  @test poly ∪ outer == outer
  @test poly ∩ outer == poly

  # all vertices on the other polygon, but not all edges
  p = Pgon(cart.([(0, 0), (2, 0), (2, 1), (0, 1)]))
  q = Pgon(cart.([(1, 0), (2, 0), (2, 1), (1, 1)]))
  @test p ∩ q == q ∩ p == q
  @test p ∪ q == q ∪ p == p
  p = Pgon(cart.([(0, 0), (3, 0), (3, 3), (2, 3), (2, 1), (1, 1), (1, 3), (0, 3)]))
  q = Pgon(cart.([(1, 2), (2, 2), (2, 3), (1, 3)]))
  @test setdiff(q, p) == q
  @test measure(p ∪ q) == measure(q ∪ p) ≈ T(8) * u"m^2"

  # CRS propagation
  q1 = Quadrangle(merc(0, 0), merc(4, 0), merc(4, 4), merc(0, 4))
  q2 = Quadrangle(merc(2, 2), merc(6, 2), merc(6, 6), merc(2, 6))
  @test crs(q1 ∪ q2) === crs(q1)
  @test crs(setdiff(q1, q2)) === crs(q1)
end

@testitem "Multi booleans" setup = [Setup] begin
  q1 = Quadrangle(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  q2 = Quadrangle(cart(1, 1), cart(2, 1), cart(2, 2), cart(1, 2))
  q3 = Quadrangle(cart(0.5, 0.5), cart(1.5, 0.5), cart(1.5, 1.5), cart(0.5, 1.5))
  q4 = Quadrangle(cart(3, 3), cart(4, 3), cart(4, 4), cart(3, 4))
  m1 = Multi([q2, q3])
  m2 = Multi([q1, q3])
  m3 = Multi([q1, q2])
  m4 = Multi([q3, q4])
  @test m1 ∩ q1 == q1 ∩ m1 == Pgon(cart(0.5, 1.0), cart(0.5, 0.5), cart(1.0, 0.5), cart(1.0, 1.0))
  @test m2 ∩ q2 == q2 ∩ m2 == Pgon(cart(1.5, 1.0), cart(1.5, 1.5), cart(1.0, 1.5), cart(1.0, 1.0))
  @test m3 ∩ q3 ==
        q3 ∩ m3 ==
        Multi([
          Pgon(cart(1.0, 0.5), cart(1.0, 1.0), cart(0.5, 1.0), cart(0.5, 0.5)),
          Pgon(cart(1.0, 1.5), cart(1.0, 1.0), cart(1.5, 1.0), cart(1.5, 1.5))
        ])
  @test m3 ∩ m4 isa MultiPolygon
  @test m4 ∩ m3 isa MultiPolygon
  @test boundingbox.(parent(m3 ∩ m4)) ==
        boundingbox.(parent(m4 ∩ m3)) ==
        [Box(cart(0.5, 0.5), cart(1, 1)), Box(cart(1, 1), cart(1.5, 1.5))]
  @test isnothing(m3 ∩ Multi([q4]))

  # overlapping boxes with disjoint polygons
  t1 = Triangle(cart(0, 0), cart(2, 0), cart(0, 2))
  t2 = Triangle(cart(2, 2), cart(1, 2), cart(2, 1))
  @test intersects(boundingbox(t1), boundingbox(t2))
  @test isnothing(Multi([t1]) ∩ Multi([t2]))

  # a hole belongs to the innermost outer ring that contains it
  p1 = Pgon([cart.([(0, 0), (12, 0), (12, 12), (0, 12)]), cart.([(2, 2), (2, 10), (10, 10), (10, 2)])])
  p2 = Pgon([cart.([(4, 4), (8, 4), (8, 8), (4, 8)]), cart.([(5, 5), (5, 7), (7, 7), (7, 5)])])
  p3 = Pgon(cart.([(50, 50), (52, 50), (52, 52), (50, 52)]))
  m = Multi([p1, p2])
  @test setdiff(m, p3) == m

  # set difference with overlapping members in either operand
  q1 = Quadrangle(cart(0, 0), cart(2, 0), cart(2, 2), cart(0, 2))
  q2 = Quadrangle(cart(1, 0), cart(3, 0), cart(3, 2), cart(1, 2))
  q3 = Quadrangle(cart(0.5, -1), cart(1.5, -1), cart(1.5, 3), cart(0.5, 3))
  m = Multi([q1, q2])
  @test area(setdiff(m, q3)) ≈ T(4) * u"m^2"
  @test area(setdiff(q3, m)) ≈ T(2) * u"m^2"

  # a disjoint polygon and two overlapping members
  q1 = Quadrangle(cart(0, 0), cart(2, 0), cart(2, 2), cart(0, 2))
  q2 = Quadrangle(cart(1, 0), cart(3, 0), cart(3, 2), cart(1, 2))
  q3 = Quadrangle(cart(5, 0), cart(6, 0), cart(6, 1), cart(5, 1))
  m = Multi([q1, q2])
  u1 = m ∪ q3
  u2 = q3 ∪ m
  @test area(u1) ≈ T(7) * u"m^2"
  @test area(u2) ≈ T(7) * u"m^2"
  @test count(p -> cart(1.5, 1) ∈ p, parent(u1)) == 1
  @test count(p -> cart(1.5, 1) ∈ p, parent(u2)) == 1

  # overlapping members in both operands
  q1 = Quadrangle(cart(0, 0), cart(2, 0), cart(2, 2), cart(0, 2))
  q2 = Quadrangle(cart(1, 0), cart(3, 0), cart(3, 2), cart(1, 2))
  q3 = Quadrangle(cart(2, 1), cart(4, 1), cart(4, 3), cart(2, 3))
  q4 = Quadrangle(cart(3, 1), cart(5, 1), cart(5, 3), cart(3, 3))
  m1 = Multi([q1, q2])
  m2 = Multi([q3, q4])
  @test area(m1 ∪ m2) ≈ T(11) * u"m^2"
  @test area(m2 ∪ m1) ≈ T(11) * u"m^2"

  # repeated members and a disjoint polygon
  q1 = Quadrangle(cart(0, 0), cart(2, 0), cart(2, 2), cart(0, 2))
  q2 = Quadrangle(cart(5, 0), cart(6, 0), cart(6, 1), cart(5, 1))
  @test area(Multi([q1, q1]) ∪ q2) ≈ T(5) * u"m^2"

  # only one disjoint member overlaps the other operand
  q1 = Quadrangle(cart(0, 0), cart(2, 0), cart(2, 2), cart(0, 2))
  q2 = Quadrangle(cart(5, 0), cart(6, 0), cart(6, 1), cart(5, 1))
  q3 = Quadrangle(cart(1, 0), cart(3, 0), cart(3, 2), cart(1, 2))
  @test area(Multi([q1, q2]) ∪ q3) ≈ T(7) * u"m^2"

  # members sharing an edge and a disjoint polygon
  q1 = Quadrangle(cart(0, 0), cart(2, 0), cart(2, 2), cart(0, 2))
  q2 = Quadrangle(cart(2, 0), cart(3, 0), cart(3, 2), cart(2, 2))
  q3 = Quadrangle(cart(5, 0), cart(6, 0), cart(6, 1), cart(5, 1))
  @test length(parent(Multi([q1, q2]) ∪ q3)) == 2

  # a member partially fills another member's hole
  p = Pgon([cart.([(0, 0), (4, 0), (4, 4), (0, 4)]), cart.([(1, 1), (1, 3), (3, 3), (3, 1)])])
  q1 = Quadrangle(cart(1, 1), cart(2, 1), cart(2, 3), cart(1, 3))
  q2 = Quadrangle(cart(5, 0), cart(6, 0), cart(6, 1), cart(5, 1))
  u = Multi([p, q1]) ∪ q2
  @test length(parent(u)) == 2
  @test area(u) ≈ T(15) * u"m^2"
  @test cart(1.5, 2) ∈ u
  @test cart(2.5, 2) ∉ u
end

@testitem "Domain booleans" setup = [Setup] begin
  grid = cartgrid(4, 4)
  cent = centroid.(grid)
  pset = PointSet(cent)
  mult = Multi(cent)
  ball = Ball(cart(0, 0), T(1))
  @test pset ∩ pset == mult
  @test pset ∩ grid == grid ∩ pset == mult
  @test pset ∩ ball == ball ∩ pset == cart(0.5, 0.5)
end

@testitem "Complements" setup = [Setup] begin
  τ = Meshes.atol(T)

  t = Triangle(cart(0, 0), cart(1, 0), cart(1, 1))
  p = !t
  r = rings(p)
  @test p isa Pgon
  @test length(r) == 2
  @test r[1] ≈ Ring(cart.([(0 - τ, 0 - τ), (1 + τ, 0 - τ), (1 + τ, 1 + τ), (0 - τ, 1 + τ)]))
  @test r[2] == Ring(cart.([(0, 0), (1, 1), (1, 0)]))

  q = Quadrangle(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  p = !q
  r = rings(p)
  @test p isa Pgon
  @test length(r) == 2
  @test r[1] ≈ Ring(cart.([(0 - τ, 0 - τ), (1 + τ, 0 - τ), (1 + τ, 1 + τ), (0 - τ, 1 + τ)]))
  @test r[2] == Ring(cart.([(0, 0), (0, 1), (1, 1), (1, 0)]))

  p = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  n = !p
  r = rings(n)
  @test n isa Pgon
  @test length(r) == 2
  @test r[1] ≈ Ring(cart.([(0 - τ, 0 - τ), (1 + τ, 0 - τ), (1 + τ, 1 + τ), (0 - τ, 1 + τ)]))
  @test r[2] == Ring(cart.([(0, 0), (0, 1), (1, 1), (1, 0)]))

  o = Ring(cart.([(0, 0), (1, 0), (1, 1), (0, 1)]))
  i1 = Ring(cart.([(0.2, 0.2), (0.4, 0.2), (0.4, 0.4), (0.2, 0.4)]))
  i2 = Ring(cart.([(0.6, 0.2), (0.8, 0.2), (0.8, 0.4), (0.6, 0.4)]))
  p = Pgon([o, reverse(i1), reverse(i2)])
  m = !p
  r = rings(m)
  @test m isa MultiPolygon
  @test length(r) == 4
  g = parent(m)
  @test length(g) == 3
  @test rings(g[1])[1] ≈ Ring(cart.([(0 - τ, 0 - τ), (1 + τ, 0 - τ), (1 + τ, 1 + τ), (0 - τ, 1 + τ)]))
  @test rings(g[1])[2] == Ring(cart.([(0, 0), (0, 1), (1, 1), (1, 0)]))
  @test rings(g[2]) == [Ring(cart.([(0.2, 0.2), (0.4, 0.2), (0.4, 0.4), (0.2, 0.4)]))]
  @test rings(g[3]) == [Ring(cart.([(0.6, 0.2), (0.8, 0.2), (0.8, 0.4), (0.6, 0.4)]))]

  b = Box(cart(0, 0), cart(1, 1))
  p = !b
  r = rings(p)
  @test p isa Pgon
  @test length(r) == 2
  @test r[1] ≈ Ring(cart.([(0 - τ, 0 - τ), (1 + τ, 0 - τ), (1 + τ, 1 + τ), (0 - τ, 1 + τ)]))
  @test r[2] == Ring(cart.([(0, 0), (0, 1), (1, 1), (1, 0)]))

  b = Ball(cart(0, 0), T(1))
  p = !b
  r = rings(p)
  @test p isa Pgon
  @test length(r) == 2
  @test r[1] ≈ Ring(cart.([(-1 - τ, -1 - τ), (1 + τ, -1 - τ), (1 + τ, 1 + τ), (-1 - τ, 1 + τ)]))
end
