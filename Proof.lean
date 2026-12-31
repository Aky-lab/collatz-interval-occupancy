theorem two_moduli_growth (M : Nat → Nat) (C : Nat)
    (early : ∀ i < 15, M i ≤ C*25099^i)
    (recurrence : ∀ i, M (i+15) ≤ 25000*M (i+14)+(99*25099^14)*M i)
    (n : Nat) : M n ≤ C*25099^n := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases small : n<15
    · exact early n small
    obtain ⟨i,eq⟩ : ∃ i, n=i+15 := ⟨n-15,by omega⟩
    subst n
    apply Nat.le_trans (recurrence i)
    apply Nat.le_trans (Nat.add_le_add (Nat.mul_le_mul_left 25000 (ih (i+14) (by omega)))
      (Nat.mul_le_mul_left ((99*25099^14)) (ih i (by omega))))
    rw [show (99*25099^14)*(C*25099^i)=99*(C*25099^(i+14)) by rw [Nat.pow_add]; ac_rfl,
        show 25099^(i+15)=25099^(i+14)*25099 by rw [Nat.pow_succ],
        ←Nat.mul_assoc C (25099^(i+14))]
    omega


set_option exponentiation.threshold 2000
theorem tilt :
    249753^4*25099 < 250000^4*25000 ∧
    2542^4 * 25000^15 < 10000^4*99*25099^14 ∧
    83251^1851 > 3^859*50000^1851 ∧ 8^665 < 2^941*3^665 ∧
    (4*941*1851-665*1851-4*859*665)*1000000 < 3*934619*665*1851 := by decide +kernel
#print axioms tilt
#print axioms two_moduli_growth

