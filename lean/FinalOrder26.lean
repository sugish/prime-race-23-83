import Std

/- Exact arithmetic only. The analytic transfer and the numerical endpoints
   are supplied by the two independently evaluated witnesses for each race. -/
namespace ExtendedOriginalRace
set_option maxRecDepth 16384
set_option maxHeartbeats 4000000
def upper23 : Rat := (3804748297350487884022329 / 1000000000000000000000000 : Rat)
def lower83 : Rat := (4259078236292462337 / 1000000000000000000 : Rat)
def margin : Rat := (454329938941974452977671 / 1000000000000000000000000 : Rat)

theorem upperWitnesses :
    (1901369184275047 / 500000000000000 : Rat) ≤ upper23 ∧ (3804748297350487884022329 / 1000000000000000000000000 : Rat) ≤ upper23 := by decide +kernel
theorem lowerWitnesses :
    lower83 ≤ (4259078236292462337 / 1000000000000000000 : Rat) ∧ lower83 ≤ (42600531723063067865543 / 10000000000000000000000 : Rat) := by decide +kernel
theorem separation : lower83 - upper23 = margin ∧ 0 < margin := by decide +kernel
theorem strictOrder : upper23 < lower83 := by decide +kernel
#print axioms upperWitnesses
#print axioms lowerWitnesses
#print axioms separation
#print axioms strictOrder
end ExtendedOriginalRace
