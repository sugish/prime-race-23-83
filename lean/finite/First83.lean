import Mathlib.Data.Nat.Prime.Defs
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.ByContra
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- A finite arithmetic certificate for the discriminant -83 race.
   Verified with Lean 4.34.1 and mathlib d13f23b723b8a846827a245b89c10fc7d3f11612.
   In that mathlib environment: lake env lean -j 1 First83.lean.
   It proves counts of ordinary primes represented by the integral principal form.
   The complex-analytic Perron calculation has a separate certificate. -/
namespace First83

set_option maxRecDepth 100000
set_option maxHeartbeats 0

def form (a b : Int) : Int := a*a+a*b+21*b*b

def represented (n : Nat) : Prop := ∃ a b : Int, (n : Int) = form a b

def boxValues : List Int :=
  (List.range 113).flatMap fun (i : Nat) =>
    (List.range 23).map fun (j : Nat) => form ((i : Int)-56) ((j : Int)-11)

def buildMask : List Int → Nat
  | [] => 0
  | a::tail => if 0 ≤ a then (1 <<< a.toNat) ||| buildMask tail else buildMask tail

-- Store the evaluated table once. The kernel checks every bit against the
-- explicitly enumerated box, whose completeness is proved in inBox_iff.

private def boxMask : Nat := 24085890822481521450782084543325513452747228616866666771135127267941090502465284647017785201256217956707547206548751546537414649632930860357369804112673669108124015836227435276041624474346310805621851837946660615255077088798692629959307782947071882719348959348694893593914240365416981638781929772002215529313735948216482312291186960859394502011012607971015190674467269161210427525626565309746044448508678241926359971267745343651490679159408759397036205991444747100879477995128195840898562030239836745009490442099279620785115231039532188369496562778196284716341059855234894041502593596459047221557295775910669735543988674590492772458908993215277328642189750228565914290152516946486863232888894629444816730862939030650746468711252475910523579744867175546195985233303550774716699505229872298306440453830600524979328790333477156466261365092736881813925711195648435033113548006543206805433851631933601870489583306909017125003473032345743845638056052533009211307044624834591322886151081086937088847506833957518307241829173825242441585511953579099979398853180463698873330208845101819090963916892924863526173772082601466748460628331963192770610435325706431889948702155216792779589820672689041190581188688120641763587057106104435830138466358801729773227800093946416270362336008269209324749319485329299181675760208399955368657097174716641075484190525295080330749690504614539954714541614014623037129950887122068323298455761374023915403047534379110664842635188886223694286122980707085856409244691646989393328886955632913787618316703394330052973441498285443153551813493136628752304786213812079725166065224538655399273960826939270715866003682716452567037786705282726369896168067907334513850355151449551044814423636420878411679307007845495647352420771498944168006507916850405173608274331650881488798975769761279053134593686634416633249908005654726008572802096430040222615673681190994612039584670326609993073171

private theorem checkedMask : buildMask boxValues = boxMask := by decide +kernel

private theorem buildMask_spec (xs : List Int) (n : Nat) :
    (buildMask xs).testBit n = true ↔ (n:Int) ∈ xs := by
  induction xs with
  | nil => simp [buildMask]
  | cons a xs ih =>
    by_cases ha : 0 ≤ a
    · have ha' : (a.toNat = n) ↔ (n:Int) = a := by omega
      simp only [buildMask, ite_eq_left ha, Nat.testBit_or, Bool.or_eq_true,
        Nat.shiftLeft_eq, Nat.one_mul, Nat.testBit_two_pow, decide_eq_true_eq,
        ih, ha', List.mem_cons]
    · simp [buildMask, ha, ih]
      omega

def inBox (n : Nat) : Bool := boxMask.testBit n

theorem inBox_iff {n : Nat} (hn : n ≤ 2539) :
    inBox n = true ↔ represented n := by
  simp only [inBox, ← checkedMask, buildMask_spec, boxValues, List.mem_flatMap,
    List.mem_map, represented]
  constructor
  · rintro ⟨i, _, j, _, hij⟩
    exact ⟨(i : Int)-56, (j : Int)-11, hij.symm⟩
  · rintro ⟨a, b, hab⟩
    have h4 : (2*a+b)^2 + 83*b^2 = 4*(n : Int) := by
      rw [hab, form]; ring
    have hn' : (n:Int) ≤ 2539 := by omega
    have hb1 : -11 ≤ b := by
      by_contra! he
      have : b ≤ -12 := by omega
      nlinarith [sq_nonneg (2*a+b), sq_nonneg (b+12)]
    have hb2 : b ≤ 11 := by
      by_contra! he
      have : 12 ≤ b := by omega
      nlinarith [sq_nonneg (2*a+b), sq_nonneg (b-12)]
    have ha1 : -56 ≤ a := by
      by_contra! he
      have : 2*a+b ≤ -101 := by omega
      nlinarith [sq_nonneg (2*a+b+101), sq_nonneg b]
    have ha2 : a ≤ 56 := by
      by_contra! he
      have : 101 ≤ 2*a+b := by omega
      nlinarith [sq_nonneg (2*a+b-101), sq_nonneg b]
    have him : (a+56).toNat ∈ List.range 113 := List.mem_range.mpr
      (show (a+56).toNat < 113 by omega)
    have hjm : (b+11).toNat ∈ List.range 23 := List.mem_range.mpr
      (show (b+11).toNat < 23 by omega)
    refine ⟨(a+56).toNat, him, (b+11).toNat, hjm, ?_⟩
    have hi : ((a+56).toNat : Int)-56 = a := by omega
    have hj : ((b+11).toNat : Int)-11 = b := by omega
    rw [hi,hj,hab]

structure Tally where
  primes : Nat
  representedPrimes : Nat
  firstPositive : Nat
  deriving DecidableEq, Repr

def primeB (n : Nat) : Bool :=
  decide (2 ≤ n) && (List.range (n.sqrt+1)).all fun m => decide (m < 2 ∨ n % m ≠ 0)

@[simp] theorem primeB_spec (n : Nat) : primeB n = true ↔ Nat.Prime n := by
  simp only [primeB, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, List.mem_range,
    Nat.prime_def_le_sqrt, Nat.dvd_iff_mod_eq_zero]
  constructor
  · rintro ⟨hn, hall⟩
    refine ⟨hn, fun m hm hs => ?_⟩
    rcases hall m (by omega) with h | h <;> omega
  · rintro ⟨hn, hall⟩
    refine ⟨hn, fun m hm => ?_⟩
    by_cases h : m < 2
    · exact Or.inl h
    · exact Or.inr (hall m (by omega) (by omega))

def advance (n : Nat) (s : Tally) : Tally :=
  if primeB n then
    let p := s.primes+1
    let a := s.representedPrimes + (if inBox n then 1 else 0)
    ⟨p, a, if s.firstPositive = 0 ∧ p < 6*a then n else s.firstPositive⟩
  else s

def run : Nat → Tally
  | 0 => ⟨0,0,0⟩
  | n+1 => advance (n+1) (run n)

theorem beforeCrossing : run 2538 = ⟨370,61,0⟩ := by decide +kernel
theorem atCrossing : run 2539 = ⟨371,62,2539⟩ := by decide +kernel

noncomputable def countUpTo (n : Nat) (predicate : Nat → Prop) : Nat := by
  classical
  exact (Finset.range (n+1)).sum (fun m => if predicate m then 1 else 0)

private theorem countUpTo_succ (n : Nat) (predicate : Nat → Prop) :
    countUpTo (n+1) predicate = countUpTo n predicate +
      (by classical exact if predicate (n+1) then 1 else 0) := by
  classical
  unfold countUpTo
  rw [Finset.sum_range_succ]

theorem counts {n : Nat} (hn : n ≤ 2539) :
    (run n).primes = countUpTo n Nat.Prime ∧
    (run n).representedPrimes = countUpTo n (fun m => Nat.Prime m ∧ represented m) := by
  classical
  induction n with
  | zero => simp [run, countUpTo, Nat.not_prime_zero]
  | succ n ih =>
    obtain ⟨h₁,h₂⟩ := ih (by omega)
    rw [run, countUpTo_succ, countUpTo_succ]
    by_cases hp : Nat.Prime (n+1) <;> by_cases hr : represented (n+1)
    all_goals
      first
      | have hb := (inBox_iff hn).2 hr
        simp [advance, hp, hr, hb, h₁, h₂]
      | have hb : inBox (n+1) = false := by
          cases he : inBox (n+1) <;> simp_all [inBox_iff hn]
        simp [advance, hp, hr, hb, h₁, h₂]

private theorem previousZero {n : Nat} (h : (run (n+1)).firstPositive = 0) :
    (run n).firstPositive = 0 := by
  by_contra hn
  by_cases hp : Nat.Prime (n+1) <;> simp [run, advance, hp, hn] at h

private theorem noLeadWhenZero (n : Nat) (h : (run n).firstPositive = 0) :
    6*(run n).representedPrimes ≤ (run n).primes := by
  induction n with
  | zero => decide
  | succ n ih =>
    have hz := previousZero h
    by_cases hp : Nat.Prime (n+1)
    · by_cases hb : inBox (n+1) = true <;>
        simp [run, advance, hp, hb, hz] at h ⊢ <;> omega
    · simpa [run, advance, hp] using ih hz

private theorem noEarlier {k n : Nat} (hk : k ≤ n) (h : (run n).firstPositive = 0) :
    6*(run k).representedPrimes ≤ (run k).primes := by
  induction n with
  | zero =>
    have : k = 0 := by omega
    subst k
    decide
  | succ n ih =>
    by_cases hkn : k ≤ n
    · exact ih hkn (previousZero h)
    · have : k = n+1 := by omega
      subst k
      exact noLeadWhenZero _ h

/-- For every smaller bound the principal form represents at most one sixth of
the primes. At 2539 it represents exactly 62 of 371 primes. -/
theorem firstCrossing :
    (∀ k < 2539, 6 * countUpTo k (fun p => Nat.Prime p ∧ represented p) ≤
      countUpTo k Nat.Prime) ∧
    countUpTo 2539 Nat.Prime = 371 ∧
    countUpTo 2539 (fun p => Nat.Prime p ∧ represented p) = 62 := by
  constructor
  · intro k hk
    obtain ⟨h₁,h₂⟩ := counts (n:=k) (by omega)
    rw [← h₁, ← h₂]
    exact noEarlier (n:=2538) (by omega) (by rw [beforeCrossing])
  · obtain ⟨h₁,h₂⟩ := counts (n:=2539) (by decide)
    rw [← h₁, ← h₂, atCrossing]
    exact ⟨rfl,rfl⟩

#print axioms inBox_iff
#print axioms beforeCrossing
#print axioms atCrossing
#print axioms firstCrossing
end First83
