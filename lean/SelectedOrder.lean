import Std

/- Input percentages are the outward endpoints of the independently checked
   interval certificates. This file checks their exact arithmetic. -/
namespace SelectedOriginalRace

def upper23 : Rat := 4086435528511 / 1000000000000
def lower83 : Rat := 4091446474434 / 1000000000000
def margin : Rat := 5010945923 / 1000000000000

theorem separation : lower83 - upper23 = margin ∧ 0 < margin := by decide +kernel
theorem simpleThreshold : upper23 < 409 / 100 ∧ 409 / 100 < lower83 := by decide +kernel

def neighborOnlyUpper : Rat := 4090110646990 / 1000000000000
def neighborOnlyLower : Rat := 4086642226063 / 1000000000000
theorem neighborOnlyOverlap :
    neighborOnlyLower - neighborOnlyUpper = -3468420927 / 1000000000000 := by decide +kernel

#print axioms separation
#print axioms simpleThreshold
#print axioms neighborOnlyOverlap
end SelectedOriginalRace
