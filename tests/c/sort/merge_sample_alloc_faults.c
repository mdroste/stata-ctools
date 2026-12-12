/* Merge and sample sorts free everything when any of their allocations fails. */
/* ctools-test: own-includes. The compiler driver does not follow this program's
 * #includes to add companion sources (tests/harness/native.py). */
#include "ctools_types.h"
int ctools_get_max_threads(void) {return 4;}
#include SORT_IMPLEMENTATION
int main(void) {
 perm_idx_t order[128];uint64_t keys[128];char *strings[128];
 for(int i=0;i<128;i++){keys[i]=128-i;strings[i]=i%2?"az":"ba";}
 for(int string=0;string<2;string++) {
  calls=0;fail_at=0;for(int i=0;i<128;i++)order[i]=i;
  assert((string?STRING_CALL:NUMERIC_CALL)==0);int allocations=calls;assert(live_count==0);
  assert(allocations>0); /* the sweep below is empty without interposed allocations */
  for(int f=1;f<=allocations;f++) {
   calls=0;fail_at=f;for(int i=0;i<128;i++)order[i]=i;
   assert((string?STRING_CALL:NUMERIC_CALL)!=0);assert(live_count==0);
  }
 }
 return 0;
}
