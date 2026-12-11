#include "roaring.h"
#include <stddef.h>
#include <stdint.h>
extern void* tmalloc(size_t);
extern void* trealloc(void*,size_t);
extern void* tcalloc(size_t,size_t);
extern void tfree(void*);
extern void* taligned(size_t,size_t);
void rb_init(void){roaring_memory_t h={.malloc=tmalloc,.realloc=trealloc,.calloc=tcalloc,.free=tfree,.aligned_malloc=taligned,.aligned_free=tfree};roaring_init_memory_hook(h);}
void* rb_new(void){return roaring_bitmap_create();}
void* rb_copy(void*p){return roaring_bitmap_copy(p);}
void rb_flip(void*p,uint32_t k){roaring_bitmap_flip_inplace(p,k,(uint64_t)k+1);}
uint32_t rb_dist(void*a,void*b){return (uint32_t)roaring_bitmap_xor_cardinality(a,b);}
void rb_free(void*p){roaring_bitmap_free(p);}
