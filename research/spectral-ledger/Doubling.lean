import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace SpectralLedger

-- C j is the normalized correlation at time 2^j times the anchor time.
theorem scaled_bound (C : ℕ → ℝ) (A B : ℝ) (ha : 1 ≤ A) (hb : 1 ≤ B)
    (hc : ∀ j, 0 ≤ C j) (step : ∀ j, C (j+1) ≤ A * B^j * (C j)^2) (j : ℕ) :
    A * B^(j+1) * C j ≤ (A * B * C 0)^(2^j) := by
  have ap : 0 < A := by linarith
  have bp : 0 < B := by linarith
  induction j with
  | zero => simp
  | succ j ih =>
    have h := hc j
    calc
      _ ≤ A * B^(j+1+1) * (A * B^j * (C j)^2) :=
        mul_le_mul_of_nonneg_left (step j) (by positivity)
      _ = (A * B^(j+1) * C j)^2 := by simp only [pow_succ B]; ring
      _ ≤ ((A * B * C 0)^(2^j))^2 := by
        exact pow_le_pow_left₀ (by positivity) ih 2
      _ = _ := by rw [← pow_mul, pow_succ 2 j]

-- Any positive spectral weight w at transfer values >= x gives the lower bound below.
theorem excludes_band (C : ℕ → ℝ) (A B w x : ℝ) (ha : 1 ≤ A) (hb : 1 ≤ B)
    (hc : ∀ j, 0 ≤ C j) (step : ∀ j, C (j+1) ≤ A * B^j * (C j)^2)
    (hw : 0 < w) (hx : A * B * C 0 < x)
    (band : ∀ j : ℕ, w * x^(2^j) ≤ C j) : False := by
  have ap : 0 < A := by linarith
  have bp : 0 < B := by linarith
  have h := hc 0
  have hn : 0 ≤ A * B * C 0 := by positivity
  have xp := lt_of_le_of_lt hn hx
  obtain ⟨n, hn'⟩ := exists_pow_lt_of_lt_one hw ((div_lt_one xp).mpr hx)
  have hle : n ≤ 2^n := Nat.le_of_lt (Nat.lt_two_pow_self)
  have hpow := pow_le_pow_of_le_one (div_nonneg hn xp.le) ((div_lt_one xp).mpr hx).le hle
  have small := lt_of_le_of_lt hpow hn'
  rw [div_pow, div_lt_iff₀ (by positivity : 0 < x^(2^n))] at small
  have one : 1 ≤ A * B^(n+1) := one_le_mul_of_one_le_of_one_le ha (one_le_pow₀ hb)
  exact (not_lt_of_ge ((band n).trans ((le_mul_of_one_le_left (hc n) one).trans
    (scaled_bound C A B ha hb hc step n)))) small

#print axioms excludes_band
end SpectralLedger
