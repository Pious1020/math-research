import Short0
import Short1
import Short2
import Short3
import Short4
import Short5
import Short6
import Middle
import Large000
import Large001
import Large002
import Large003
import Large004
import Large005
import Large006
import Large007
import Large008
import Large009
import Large010
import Large011
import Large012
import Large013
import Large014
import Large015
import Large016
import Large017
import Large018
import Large019
import Large020
import Large021
import Large022
import Large023
import Large024
import Large025
import Large026
import Large027
import Large028
import Large029
import Large030
import Large031
import Large032
import Large033
import Large034
import Large035
import Large036
import Large037
import Large038
import Large039
import Large040
import Large041
import Large042
import Large043
import Large044
import Large045
namespace PrimeWindows
theorem low : Range 1 61 := merge (merge Short0.covers Short1.covers) (merge Short2.covers Short3.covers)
theorem middle : Range 63 677 := merge Short4.covers Short5.covers
theorem tall : Range 680 2220000000000 := merge (merge Short6.covers Middle.covers)
  (merge (merge (merge (merge (merge (merge Large000.covers Large001.covers) (merge Large002.covers Large003.covers)) (merge (merge Large004.covers Large005.covers) (merge Large006.covers Large007.covers))) (merge (merge (merge Large008.covers Large009.covers) (merge Large010.covers Large011.covers)) (merge (merge Large012.covers Large013.covers) (merge Large014.covers Large015.covers)))) (merge (merge (merge (merge Large016.covers Large017.covers) (merge Large018.covers Large019.covers)) (merge (merge Large020.covers Large021.covers) (merge Large022.covers Large023.covers))) (merge (merge (merge Large024.covers Large025.covers) (merge Large026.covers Large027.covers)) (merge (merge Large028.covers Large029.covers) (merge Large030.covers Large031.covers))))) (merge (merge (merge (merge Large032.covers Large033.covers) (merge Large034.covers Large035.covers)) (merge (merge Large036.covers Large037.covers) (merge Large038.covers Large039.covers))) (merge (merge (merge Large040.covers Large041.covers) (merge Large042.covers Large043.covers)) (merge Large044.covers Large045.covers))))
end PrimeWindows
#print axioms PrimeWindows.low
#print axioms PrimeWindows.middle
#print axioms PrimeWindows.tall
