/- Combinatorial core of Lemma 5, Case 1 (PROOF.md). Lean 4 core only, no Mathlib.
   B : rows → columns → Fin q. R a list of distinct rows, pairwise separated by some column.
   Then there are rho ∈ R and pairs (r_1,c_1),…,(r_T,c_T) with |R| ≤ q^T such that
   B r_t c_t ≠ B rho c_t, and B r_t c_s = B rho c_s for s < t.
   So after one pivot turning B r c into B r c - B rho c, these pairs are a triangular block. -/

theorem length_le_mul {α : Type} {q : Nat} (f : α → Fin q) (M : Nat) :
    ∀ (k : Nat) (L : List α), (∀ a ∈ L, (f a).val < k) →
      (∀ v : Fin q, (L.filter (fun a => decide (f a = v))).length ≤ M) → L.length ≤ k * M := by
  intro k
  induction k with
  | zero =>
    intro L h _
    cases L with
    | nil => simp
    | cons a t => exact absurd (h a (by simp)) (by omega)
  | succ k ih =>
    intro L h hM
    have hsplit : ∀ L : List α, L.length = (L.filter (fun a => decide ((f a).val = k))).length
        + (L.filter (fun a => !decide ((f a).val = k))).length := by
      intro L
      induction L with
      | nil => simp
      | cons a t iht =>
        by_cases hc : (f a).val = k
        · simp [List.filter_cons, hc]; omega
        · simp [List.filter_cons, hc]; omega
    have h1 : (L.filter (fun a => decide ((f a).val = k))).length ≤ M := by
      by_cases hk : k < q
      · have := hM ⟨k, hk⟩
        have e : (fun a => decide (f a = (⟨k, hk⟩ : Fin q))) = (fun a => decide ((f a).val = k)) := by
          funext a; simp [Fin.ext_iff]
        rwa [e] at this
      · have : L.filter (fun a => decide ((f a).val = k)) = [] := by
          rw [List.filter_eq_nil_iff]
          intro a _
          have := (f a).isLt
          simp; omega
        simp [this]
    have h2 : (L.filter (fun a => !decide ((f a).val = k))).length ≤ k * M := by
      apply ih
      · intro a ha
        rw [List.mem_filter] at ha
        have := h a ha.1
        have h3 := ha.2
        simp at h3
        omega
      · intro v
        refine Nat.le_trans ?_ (hM v)
        rw [List.filter_filter]
        have e : (fun a => decide (f a = v) && !decide ((f a).val = k))
            = (fun a => !decide ((f a).val = k) && decide (f a = v)) := by
          funext a; exact Bool.and_comm _ _
        rw [e, ← List.filter_filter]
        exact List.length_filter_le _ _
    rw [hsplit L, Nat.succ_mul]; omega

theorem exists_large_class {α : Type} {q : Nat} (f : α → Fin q) (L : List α) (hL : 0 < L.length) :
    ∃ v : Fin q, L.length ≤ q * (L.filter (fun a => decide (f a = v))).length := by
  apply Classical.byContradiction
  intro hne
  have hlt : ∀ v : Fin q, q * (L.filter (fun a => decide (f a = v))).length < L.length := by
    intro v
    apply Nat.lt_of_not_le
    intro hv
    exact hne ⟨v, hv⟩
  have hq : 0 < q := by
    cases L with
    | nil => simp at hL
    | cons a _ => exact Nat.lt_of_le_of_lt (Nat.zero_le _) (f a).isLt
  have hM : ∀ v : Fin q, (L.filter (fun a => decide (f a = v))).length ≤ (L.length - 1) / q := by
    intro v
    rw [Nat.le_div_iff_mul_le hq, Nat.mul_comm]
    have := hlt v
    omega
  have := length_le_mul f _ q L (fun a _ => (f a).isLt) hM
  have h2 := Nat.mul_div_le (L.length - 1) q
  omega

theorem triangular_family {α κ : Type} {q : Nat} (B : α → κ → Fin q) :
    ∀ (n : Nat) (R : List α), R.length ≤ n → 0 < R.length → R.Nodup →
      (∀ a ∈ R, ∀ b ∈ R, a ≠ b → ∃ c, B a c ≠ B b c) →
      ∃ rho ∈ R, ∃ S : List (α × κ), R.length ≤ q ^ S.length ∧
        (∀ p ∈ S, p.1 ∈ R ∧ B p.1 p.2 ≠ B rho p.2) ∧
        S.Pairwise (fun p p' => B p'.1 p.2 = B rho p.2) := by
  intro n
  induction n with
  | zero => intro R h1 h2; omega
  | succ n ih =>
    intro R hn hpos hnd hsep
    match R, hn, hpos, hnd, hsep with
    | [a], _, _, _, _ => exact ⟨a, by simp, [], by simp, by simp, by simp⟩
    | a :: b :: t, hn, hpos, hnd, hsep =>
      have hab : a ≠ b := by
        intro h; subst h; simp at hnd
      obtain ⟨c, hc⟩ := hsep a (by simp) b (by simp) hab
      obtain ⟨v, hv⟩ := exists_large_class (fun r => B r c) (a :: b :: t) hpos
      have hr : ∃ r ∈ (a :: b :: t), B r c ≠ v := by
        by_cases h : B a c = v
        · exact ⟨b, by simp, fun h' => hc (h.trans h'.symm)⟩
        · exact ⟨a, by simp, h⟩
      obtain ⟨r, hrR, hrv⟩ := hr
      generalize hR : a :: b :: t = R at *
      have hlt : (R.filter (fun r => decide (B r c = v))).length < R.length := by
        apply Nat.lt_of_le_of_ne (List.length_filter_le _ _)
        intro he
        rw [List.length_filter_eq_length_iff] at he
        have := he r hrR
        simp at this
        exact hrv this
      have hp' : 0 < (R.filter (fun r => decide (B r c = v))).length := by
        apply Nat.pos_of_ne_zero
        intro h0
        rw [h0] at hv
        omega
      obtain ⟨rho, hrho, S, hS1, hS2, hS3⟩ := ih (R.filter (fun r => decide (B r c = v)))
        (by omega) hp' (hnd.filter _)
        (fun x hx y hy hxy => hsep x (List.mem_filter.1 hx).1 y (List.mem_filter.1 hy).1 hxy)
      have hrhov : B rho c = v := by simpa using (List.mem_filter.1 hrho).2
      refine ⟨rho, (List.mem_filter.1 hrho).1, (r, c) :: S, ?_, ?_, ?_⟩
      · rw [List.length_cons, Nat.pow_succ, Nat.mul_comm]
        exact Nat.le_trans hv (Nat.mul_le_mul_left q hS1)
      · intro p hp
        rcases List.mem_cons.1 hp with h | h
        · subst h; exact ⟨hrR, by simpa [hrhov] using hrv⟩
        · exact ⟨(List.mem_filter.1 (hS2 p h).1).1, (hS2 p h).2⟩
      · rw [List.pairwise_cons]
        refine ⟨?_, hS3⟩
        intro p hp
        have := (List.mem_filter.1 (hS2 p hp).1).2
        simp at this
        simp [hrhov, this]

#print axioms triangular_family
