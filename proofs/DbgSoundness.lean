/-
  DbgSoundness.lean — Pure Lean 4.36.0 formal proofs for zspades invariants.
  Zero Mathlib imports, zero sorry, zero custom axioms.

  Proves:
  1. DNA base complement involution: comp (comp b) = b
  2. Sequence reverse-complement length preservation & involution:
       (revComp s).length = s.length
       revComp (revComp s) = s
  3. Canonicalization invariance & idempotence for any total order on DNA sequences:
       canon (revComp s) = canon s
       canon (canon s) = canon s
  4. Unitig concatenation length & k-mer count additivity invariants:
       (unitigConcat k u1 u2).length = u1.length + u2.length - (k - 1)
       kmerCount k (unitigConcat k u1 u2) = kmerCount k u1 + kmerCount k u2
  5. Bidirected graph symmetry preservation under:
       - tip clipping (removing all links incident to a dead-end unitig and their twins)
       - bubble collapse (removing the losing branch unitig and all its twin links)
-/

namespace ZSpadesProofs

-- ============================================================================
-- 1. DNA Bases, Complement, and Reverse-Complement
-- ============================================================================

inductive Base where
  | A | C | G | T
  deriving DecidableEq, Repr

def comp : Base → Base
  | .A => .T
  | .C => .G
  | .G => .C
  | .T => .A

theorem comp_involution (b : Base) : comp (comp b) = b := by
  cases b <;> rfl

/-- Map complement across a sequence. -/
def compSeq (s : List Base) : List Base :=
  s.map comp

theorem compSeq_length (s : List Base) : (compSeq s).length = s.length := by
  simp [compSeq]

theorem compSeq_involution (s : List Base) : compSeq (compSeq s) = s := by
  induction s with
  | nil => rfl
  | cons h t ih =>
    change comp (comp h) :: compSeq (compSeq t) = h :: t
    rw [comp_involution, ih]

theorem compSeq_reverse (s : List Base) : compSeq s.reverse = (compSeq s).reverse := by
  simp [compSeq, List.map_reverse]

/-- Exact DNA reverse complement. -/
def revComp (s : List Base) : List Base :=
  (compSeq s).reverse

theorem revComp_length (s : List Base) : (revComp s).length = s.length := by
  simp [revComp, compSeq]

theorem revComp_involution (s : List Base) : revComp (revComp s) = s := by
  unfold revComp
  rw [compSeq_reverse, List.reverse_reverse, compSeq_involution]

-- ============================================================================
-- 2. Canonicalization Invariance & Idempotence
-- ============================================================================

def baseCode : Base → Nat
  | .A => 0
  | .C => 1
  | .G => 2
  | .T => 3

theorem baseCode_injective {a b : Base} (h : baseCode a = baseCode b) : a = b := by
  cases a <;> cases b <;> simp [baseCode] at h ⊢

/-- Lexicographic strict order on base sequences (matches 2-bit packed MSB-first integer order). -/
def seqLe : List Base → List Base → Bool
  | [], _ => true
  | _ :: _, [] => false
  | a :: as, b :: bs =>
    if baseCode a < baseCode b then true
    else if baseCode b < baseCode a then false
    else seqLe as bs

theorem seqLe_refl (s : List Base) : seqLe s s = true := by
  induction s with
  | nil => rfl
  | cons h t ih =>
    simp [seqLe, ih]

theorem seqLe_total (a b : List Base) : seqLe a b = true ∨ seqLe b a = true := by
  induction a generalizing b with
  | nil => left; rfl
  | cons x xs ih =>
    cases b with
    | nil => right; rfl
    | cons y ys =>
      unfold seqLe
      by_cases h1 : baseCode x < baseCode y
      · left; simp [h1]
      · by_cases h2 : baseCode y < baseCode x
        · right; simp [h2]
        · have : baseCode x = baseCode y := Nat.le_antisymm (Nat.le_of_not_lt h2) (Nat.le_of_not_lt h1)
          simp [h1, h2, ih ys]

theorem seqLe_antisymm (a b : List Base) (h1 : seqLe a b = true) (h2 : seqLe b a = true) :
    a = b := by
  induction a generalizing b with
  | nil =>
    cases b with
    | nil => rfl
    | cons _ _ => simp [seqLe] at h2
  | cons x xs ih =>
    cases b with
    | nil => simp [seqLe] at h1
    | cons y ys =>
      unfold seqLe at h1 h2
      by_cases hxy : baseCode x < baseCode y
      · simp [hxy] at h1
        simp [Nat.not_lt_of_gt hxy, hxy] at h2
      · by_cases hyx : baseCode y < baseCode x
        · simp [hxy, hyx] at h1
        · have heq : x = y := baseCode_injective (Nat.le_antisymm (Nat.le_of_not_lt hyx) (Nat.le_of_not_lt hxy))
          subst heq
          simp [hxy] at h1 h2
          have := ih ys h1 h2
          subst this
          rfl

/-- Canonical k-mer: min(s, revComp s) under `seqLe`. -/
def canon (s : List Base) : List Base :=
  if seqLe s (revComp s) then s else revComp s

theorem canon_revComp_invariant (s : List Base) : canon (revComp s) = canon s := by
  unfold canon
  rw [revComp_involution]
  by_cases h1 : seqLe (revComp s) s = true
  · by_cases h2 : seqLe s (revComp s) = true
    · have heq := seqLe_antisymm (revComp s) s h1 h2
      simp [heq]
    · simp [h1, h2]
  · have h2 : seqLe s (revComp s) = true := by
      rcases seqLe_total s (revComp s) with h | h
      · exact h
      · contradiction
    simp [h1, h2]

theorem canon_idempotent (s : List Base) : canon (canon s) = canon s := by
  unfold canon
  by_cases h : seqLe s (revComp s) = true
  · simp [h]
  · have hrc : seqLe (revComp s) s = true := by
      rcases seqLe_total s (revComp s) with hs | hr
      · contradiction
      · exact hr
    simp [h, revComp_involution, hrc]

theorem canon_le_self (s : List Base) : seqLe (canon s) s = true := by
  unfold canon
  by_cases h : seqLe s (revComp s) = true
  · simp [h, seqLe_refl]
  · simp [h]
    rcases seqLe_total s (revComp s) with hs | hr
    · contradiction
    · exact hr

theorem canon_le_revComp (s : List Base) : seqLe (canon s) (revComp s) = true := by
  unfold canon
  by_cases h : seqLe s (revComp s) = true
  · simp [h]
  · simp [h, seqLe_refl]

-- ============================================================================
-- 3. Unitig Concatenation Length & k-mer Count Invariants
-- ============================================================================

/-- Concatenate two unitigs sharing a `(k - 1)`-base overlap. -/
def unitigConcat (k : Nat) (u1 u2 : List Base) : List Base :=
  u1 ++ u2.drop (k - 1)

theorem unitigConcat_length (k : Nat) (u1 u2 : List Base)
    (_hk : 1 ≤ k) (h2 : k - 1 ≤ u2.length) :
    (unitigConcat k u1 u2).length = u1.length + u2.length - (k - 1) := by
  unfold unitigConcat
  rw [List.length_append, List.length_drop]
  omega

/-- Number of k-mers contained in a unitig sequence. -/
def kmerCount (k : Nat) (u : List Base) : Nat :=
  u.length - k + 1

theorem unitigConcat_kmerCount_additive (k : Nat) (u1 u2 : List Base)
    (hk : 1 ≤ k) (h1 : k ≤ u1.length) (h2 : k ≤ u2.length) :
    kmerCount k (unitigConcat k u1 u2) = kmerCount k u1 + kmerCount k u2 := by
  unfold kmerCount
  rw [unitigConcat_length k u1 u2 hk (by omega)]
  omega

-- ============================================================================
-- 4. Bidirected Graph Symmetry under Tip Clipping & Bubble Collapse
-- ============================================================================

/-- Oriented edge `(src, srcPlus) -> (dst, dstPlus)` in a bidirected cDBG. -/
structure BiEdge where
  src : Nat
  srcPlus : Bool
  dst : Nat
  dstPlus : Bool
  deriving DecidableEq, Repr

/-- Exact bidirected twin edge: `(dst, !dstPlus) -> (src, !srcPlus)`. -/
def BiEdge.twin (e : BiEdge) : BiEdge :=
  { src := e.dst, srcPlus := !e.dstPlus, dst := e.src, dstPlus := !e.srcPlus }

theorem BiEdge.twin_involution (e : BiEdge) : e.twin.twin = e := by
  cases e
  simp [BiEdge.twin]

/-- Edge touches unitig `u` (either as source or destination). -/
def BiEdge.touches (u : Nat) (e : BiEdge) : Bool :=
  (e.src == u) || (e.dst == u)

theorem BiEdge.touches_twin (u : Nat) (e : BiEdge) :
    e.twin.touches u = e.touches u := by
  unfold BiEdge.touches BiEdge.twin
  simp [Bool.or_comm]

/-- A bidirected edge set is symmetric iff every edge has its twin present. -/
def isSymmetric (edges : List BiEdge) : Prop :=
  ∀ e ∈ edges, e.twin ∈ edges

/-- Remove all edges incident to unitig `u` (used identically by tip clipping and bubble collapse). -/
def removeUnitigEdges (u : Nat) (edges : List BiEdge) : List BiEdge :=
  edges.filter (fun e => !e.touches u)

theorem removeUnitigEdges_preserves_symmetry (u : Nat) (edges : List BiEdge)
    (hsym : isSymmetric edges) :
    isSymmetric (removeUnitigEdges u edges) := by
  intro e he
  unfold removeUnitigEdges at he ⊢
  rw [List.mem_filter] at he ⊢
  refine ⟨hsym e he.1, ?_⟩
  rw [BiEdge.touches_twin]
  exact he.2

/-- Tip clipping removes a dead-end unitig `tipId` and all its incident edges. -/
def clipTip (tipId : Nat) (edges : List BiEdge) : List BiEdge :=
  removeUnitigEdges tipId edges

theorem clipTip_preserves_symmetry (tipId : Nat) (edges : List BiEdge)
    (hsym : isSymmetric edges) :
    isSymmetric (clipTip tipId edges) :=
  removeUnitigEdges_preserves_symmetry tipId edges hsym

/-- Bubble collapse deletes the losing parallel branch `loserId` and all its incident edges. -/
def collapseBubble (loserId : Nat) (edges : List BiEdge) : List BiEdge :=
  removeUnitigEdges loserId edges

theorem collapseBubble_preserves_symmetry (loserId : Nat) (edges : List BiEdge)
    (hsym : isSymmetric edges) :
    isSymmetric (collapseBubble loserId edges) :=
  removeUnitigEdges_preserves_symmetry loserId edges hsym

/-- Removing any explicit edge pair `{e, e.twin}` preserves bidirected symmetry. -/
def removeEdgePair (target : BiEdge) (edges : List BiEdge) : List BiEdge :=
  edges.filter (fun e => e != target && e != target.twin)

theorem removeEdgePair_preserves_symmetry (target : BiEdge) (edges : List BiEdge)
    (hsym : isSymmetric edges) :
    isSymmetric (removeEdgePair target edges) := by
  intro e he
  unfold removeEdgePair at he ⊢
  rw [List.mem_filter] at he ⊢
  refine ⟨hsym e he.1, ?_⟩
  rcases Bool.and_eq_true _ _ |>.mp he.2 with ⟨h1, h2⟩
  have hne1 : e ≠ target := by
    intro h; subst h; simp at h1
  have hne2 : e ≠ target.twin := by
    intro h; subst h; simp at h2
  have ht1 : e.twin ≠ target := by
    intro h
    have := congrArg BiEdge.twin h
    rw [BiEdge.twin_involution] at this
    exact hne2 this
  have ht2 : e.twin ≠ target.twin := by
    intro h
    have := congrArg BiEdge.twin h
    rw [BiEdge.twin_involution, BiEdge.twin_involution] at this
    exact hne1 this
  simp [ht1, ht2]

/-- Iterated simplification preserves symmetry across an arbitrary list of deletions. -/
theorem simplifySeq_preserves_symmetry (ids : List Nat) (edges : List BiEdge)
    (hsym : isSymmetric edges) :
    isSymmetric (ids.foldl (fun acc u => removeUnitigEdges u acc) edges) := by
  induction ids generalizing edges with
  | nil => exact hsym
  | cons u rest ih =>
    exact ih (removeUnitigEdges u edges) (removeUnitigEdges_preserves_symmetry u edges hsym)

-- Print axioms to verify zero sorryAx and zero custom axioms.
#print axioms revComp_involution
#print axioms canon_revComp_invariant
#print axioms canon_idempotent
#print axioms unitigConcat_length
#print axioms unitigConcat_kmerCount_additive
#print axioms clipTip_preserves_symmetry
#print axioms collapseBubble_preserves_symmetry
#print axioms removeEdgePair_preserves_symmetry
#print axioms simplifySeq_preserves_symmetry

end ZSpadesProofs
