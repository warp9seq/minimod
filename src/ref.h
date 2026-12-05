/**
 * @file ref.h
 * @brief reference genome loading header

MIT License

Copyright (c) 2024 Suneth Samarasinghe

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.


******************************************************************************/

#ifndef REF_H
#define REF_H

#include <stdint.h>

typedef struct {
    int32_t ref_seq_length;
    char * forward;
} ref_t;

static const char base_complement_lookup[256] = { ['A'] = 'T', ['C'] = 'G', ['G'] = 'C', ['T'] = 'A', ['U'] = 'A', ['N'] = 'N', ['a'] = 't', ['c'] = 'g', ['g'] = 'c', ['t'] = 'a', ['u'] = 'a', ['n'] = 'n' };

static inline int ref_in_context(const ref_t * ref, int32_t pos, const char * ctx, int m, int rev) {
    int32_t s = pos - m + 1;
    if (s < 0) s = 0;
    int32_t e = ref->ref_seq_length - m;
    if (e > pos) e = pos;
    for (; s <= e; s++) {
        int k = 0;
        if (rev) while (k < m && ref->forward[s + k] == base_complement_lookup[(unsigned char)ctx[m - 1 - k]]) k++;
        else     while (k < m && ref->forward[s + k] == ctx[k]) k++;
        if (k == m) return 1;
    }
    return 0;
}

void load_ref(const char * genome);
int has_chr(const char * chr);
void destroy_ref(void);
ref_t * get_ref(const char * chr);
void destroy_ref_forward();

#endif
