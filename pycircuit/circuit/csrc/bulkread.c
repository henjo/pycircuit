/* bulkread.c -- the bulk import's plain lines read in C (`_bulkread_c`).

   THE NETLIST'S TOP FILE UNDER `spice_import`'s BULK TAKE.  BR_OPEN reads
   the file once and declines it -- the Python reader then reads it as it
   reads any file -- where it holds what this reader does not read exactly
   as the Python does: a byte >= 0x80, a carriage return or a control
   character but the tab (text mode's decoding and newlines, `str.strip`'s
   blanks), a `;` or a `$` (`_strip_comments`' walk), a line whose text
   starts with `+` (a continuation), a `.subckt`, `.ends`, `.include`,
   `.inc`, `.lib`, `.control` or `.endc` (the reader's context), a line
   longer than `hbcap`, more `*COMP` candidates than `cap`.  Else it lists
   the lines `_COMP` could match as read -- blanks, `*`, blanks, `comp` in
   any case: the Python's pattern decides them -- and BR_RUN reads the
   file's lines in order: the title not read, blank and `*` lines skipped,
   each other line, without its blanks at either end, either TAKEN -- one
   of `_Take`'s forms, below -- or HANDED BACK (BR_LINE) for the Python's
   loop to read as it reads any line (its take tried first, then the record
   path), the next run going on after it.  So every element keeps its place
   among the takes and the records.

   THE FORMS TAKEN, `_Take`'s and no more (a line in doubt is handed back
   and the Python's take decides it), the line in lower case: its first
   letter `r` or `c` (`_plain`) or, with `shorts`, `v` (`_short`): none of
   `( ) , = { } ' "`, four words split at blanks, the fourth a number
   (`number_of`) -- a resistor's not 0, a 0 V source's 0; `i` (`_pulse`):
   `pulse` in it, none of `= { } ' "`, its words the runs between blanks,
   `(`, `)` and `,` -- a number before `pulse` dropped, then `pulse` and
   seven numbers.  No `.` in the name or a node.  Each node interned (an
   id; its name handed over once), each name's FNV-1a hash (`name_hash`;
   `_bulkread_c.name_hash` the same); each value word's answer kept by its
   text (`cached_number`: a grid writes a few hundred values millions of
   times). */
#define _GNU_SOURCE
#include <stdint.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <locale.h>
#include "bulkread.h"

/* SPICE's scale factors as `spicecard.number` applies them, in its order:
   each factor's `%g` text read as Python reads it -- `k`'s an integer (a
   whole number's product exact before the one rounding), every other a
   double */
static const char *const SUFFIX[] = {"meg", "mil", "t", "g", "k", "m", "u", "n", "p", "f", "a"};
static const char *const FACTOR[] = {"1e+06", "2.54e-05", "1e+12", "1e+09", "1000", "0.001",
                                     "1e-06", "1e-09", "1e-12", "1e-15", "1e-18"};
enum { NSUFFIX = 11, KILO = 4, NUMBER_MAX = 300 };

/* a byte's classes: a blank (CB), a separator of `_items`' plain split
   (CS: `( ) ,`), one `_items` reads apart (CA: `= { } ' "`), one the file
   is declined on (CX: >= 0x80, a control character but the tab, `;`, `$`) */
enum { CB = 1, CS = 2, CA = 4, CX = 8 };
static const unsigned char CLASS[256] = {
    8, 8, 8, 8, 8, 8, 8, 8, 8, 1, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    1, 0, 4, 0, 8, 0, 0, 4, 2, 2, 0, 0, 2, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 4, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 4, 0, 0,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8
};

static int is_digit(char c) { return c >= '0' && c <= '9'; }
static int is_blank(char c) { return CLASS[(unsigned char) c] & CB; }
static char lower(char c) { return (char) (c >= 'A' && c <= 'Z' ? c + 32 : c); }

/* a decimal text's double, correctly rounded as Python's `float` reads it:
   strtod in the "C" locale whatever the process's */
static double c_strtod(const char *t)
{
    static locale_t cl;
    if (!cl) cl = newlocale(LC_NUMERIC_MASK, "C", (locale_t) 0);
    return cl ? strtod_l(t, NULL, cl) : strtod(t, NULL);
}

/* FNV-1a over the name's bytes, as an int64 */
static int64_t name_hash(const char *p, long n)
{
    uint64_t h = 14695981039346656037ULL;
    long i;
    for (i = 0; i < n; i++) {
        h ^= (unsigned char) p[i];
        h *= 1099511628211ULL;
    }
    return (int64_t) h;
}

/* `spicecard.number` of the lower-case word `w` (n bytes): its regex's
   form -- a sign, the digits (an exponent only with its digits), letters
   to the end -- read as `number` reads it: whole digits (no `.`, no
   exponent) an integer, times the factor (`k`'s exactly), the sign last --
   an integer's 0 negated is 0.  1 with `*v`, or 0: not a number (or longer
   than NUMBER_MAX: the Python's reading decides) */
static int number_of(const char *w, long n, double *v)
{
    long i = 0, d0, dend, j, k;
    int neg = 0, whole = 1;
    char tmp[NUMBER_MAX + 8];
    double x;
    if (n < 1 || n > NUMBER_MAX) return 0;
    if (w[0] == '+' || w[0] == '-') neg = w[i++] == '-';
    d0 = i;
    if (i < n && is_digit(w[i])) {
        while (i < n && is_digit(w[i])) i++;
        if (i < n && w[i] == '.') {
            whole = 0;
            for (i++; i < n && is_digit(w[i]); i++) {}
        }
    } else if (i + 1 < n && w[i] == '.' && is_digit(w[i + 1])) {
        whole = 0;
        for (i++; i < n && is_digit(w[i]); i++) {}
    } else {
        return 0;
    }
    if (i < n && w[i] == 'e') {
        j = i + 1;
        if (j < n && (w[j] == '+' || w[j] == '-')) j++;
        if (j < n && is_digit(w[j])) {
            whole = 0;
            while (j < n && is_digit(w[j])) j++;
            i = j;
        }
    }
    dend = i;
    for (j = i; j < n; j++)
        if (!((w[j] >= 'a' && w[j] <= 'z') || w[j] == '_')) return 0;
    memcpy(tmp, w + d0, (size_t) (dend - d0));
    tmp[dend - d0] = '\0';
    for (k = 0; k < NSUFFIX; k++) {
        size_t sl = strlen(SUFFIX[k]);
        if ((size_t) (n - dend) >= sl && memcmp(w + dend, SUFFIX[k], sl) == 0) break;
    }
    if (k == KILO && whole) {
        memcpy(tmp + (dend - d0), "000", 4);
        x = c_strtod(tmp);
    } else {
        x = c_strtod(tmp);
        if (k < NSUFFIX) x = x * c_strtod(FACTOR[k]);
    }
    if (neg) x = (whole && (k == KILO || k == NSUFFIX) && x == 0.0) ? 0.0 : -x;
    *v = x;
    return 1;
}

/* the file's next line (its bytes without the newline): 1, 0 at its end,
   -1 a line past BR_LINE_MAX or a read failed */
static int next_line(bulkread_own_t *o, const char **line, long *n)
{
    for (;;) {
        char *nl = o->bpos < o->blen
            ? memchr(o->buf + o->bpos, '\n', (size_t) (o->blen - o->bpos)) : NULL;
        size_t got;
        if (nl) {
            *line = o->buf + o->bpos;
            *n = nl - (o->buf + o->bpos);
            o->bpos = nl - o->buf + 1;
            return 1;
        }
        if (o->eof) {
            if (o->bpos >= o->blen) return 0;
            *line = o->buf + o->bpos;
            *n = o->blen - o->bpos;
            o->bpos = o->blen;
            return 1;
        }
        if (o->blen - o->bpos > BR_LINE_MAX) return -1;
        memmove(o->buf, o->buf + o->bpos, (size_t) (o->blen - o->bpos));
        o->blen -= o->bpos;
        o->bpos = 0;
        got = fread(o->buf + o->blen, 1, BR_BUF, (FILE *) o->fh);
        if (got < BR_BUF && ferror((FILE *) o->fh)) return -1;
        o->blen += (long) got;
        if (got < BR_BUF) o->eof = 1;
    }
}

/* the line's text without its blanks at either end */
static void strip(const char **p, long *n)
{
    while (*n && is_blank(**p)) { (*p)++; (*n)--; }
    while (*n && is_blank((*p)[*n - 1])) (*n)--;
}

/* a directive this reader declines the file on, the line's first word: 1 */
static int declined_directive(const char *p, long n)
{
    static const char *const D[] = {".subckt", ".ends", ".include", ".inc", ".lib", ".control",
                                    ".endc"};
    long w = 0, k;
    char low[16];
    while (w < n && !is_blank(p[w])) w++;
    if (w >= 16) return 0;
    for (k = 0; k < w; k++) low[k] = lower(p[k]);
    for (k = 0; k < 7; k++)
        if ((long) strlen(D[k]) == w && memcmp(low, D[k], (size_t) w) == 0) return 1;
    return 0;
}

/* the line `p` (n bytes) may be a `*COMP` line -- blanks, `*`, blanks,
   `comp` in any case -- as `_COMP` reads one: 1 */
static int comp_candidate(const char *p, long n)
{
    long i = 0, k;
    while (i < n && is_blank(p[i])) i++;
    if (i >= n || p[i++] != '*') return 0;
    while (i < n && is_blank(p[i])) i++;
    if (n - i < 4) return 0;
    for (k = 0; k < 4; k++) if (lower(p[i + k]) != "comp"[k]) return 0;
    return 1;
}

/* BR_OPEN's read: why the file is declined, or BR_WHY_NONE with its
   `*COMP` candidates listed */
static long precheck(bulkread_t *s, bulkread_own_t *o)
{
    const char *line;
    long n, i, st, lineno = 0, used = 0;
    s->nst = 0;
    while ((st = next_line(o, &line, &n)) == 1) {
        const char *t = line;
        long tn = n;
        lineno++;
        if (n > s->hbcap) return BR_WHY_LONG;
        for (i = 0; i < n; i++)
            if (CLASS[(unsigned char) line[i]] & CX)
                return line[i] == ';' || line[i] == '$' ? BR_WHY_COMMENT : BR_WHY_BYTE;
        if (comp_candidate(line, n)) {
            if (s->nst >= s->cap || used + n > 4 * s->hbcap) return BR_WHY_STARS;
            memcpy(s->stbuf + used, line, (size_t) n);
            s->stlen[s->nst] = n;
            s->stline[s->nst++] = lineno;
            used += n;
        }
        if (s->title && lineno == 1) continue;
        strip(&t, &tn);
        if (!tn || t[0] == '*') continue;
        if (t[0] == '+') return BR_WHY_CONT;
        if (t[0] == '.' && declined_directive(t, tn)) return BR_WHY_DIRECTIVE;
    }
    return st < 0 ? BR_WHY_LONG : BR_WHY_NONE;
}

/* the node table twice as large where it is full -- its arrays, its arena
   (`need` bytes more), its slots rehashed: 1, or 0 (no memory) */
static int grow(bulkread_own_t *o, long need)
{
    long i;
    if (o->nnode >= o->ncap) {
        long nc = 2 * o->ncap;
        int64_t *off, *len;
        if (!(off = realloc(o->off, (size_t) nc * sizeof *off))) return 0;
        o->off = off;
        if (!(len = realloc(o->len, (size_t) nc * sizeof *len))) return 0;
        o->len = len;
        o->ncap = nc;
    }
    if (o->alen + need > o->acap) {
        long na = 2 * (o->acap + need);
        char *ar = realloc(o->arena, (size_t) na);
        if (!ar) return 0;
        o->arena = ar;
        o->acap = na;
    }
    if (2 * (o->nnode + 1) > o->tcap) {
        long nt = 2 * o->tcap;
        uint64_t *sl = calloc((size_t) nt, sizeof *sl);
        if (!sl) return 0;
        for (i = 0; i < o->tcap; i++) {
            long j;
            if (!o->slot[i]) continue;
            j = (long) ((o->slot[i] >> 32) & (uint64_t) (nt - 1));
            while (sl[j]) j = (j + 1) & (nt - 1);
            sl[j] = o->slot[i];
        }
        free(o->slot);
        o->slot = sl;
        o->tcap = nt;
    }
    return 1;
}

/* the node `p` (n bytes, lower case)'s id -- a new one interned and its
   name put in the run's `nbuf` -- or -1 (no memory).  A slot is one word:
   the name's hash's high half, its id + 1 in the low half; the slot's
   index that half's low bits, so a probe reads one word and the name is
   compared only where the halves agree. */
static long node_id(bulkread_t *s, bulkread_own_t *o, const char *p, long n)
{
    uint64_t hi = (uint64_t) name_hash(p, n) & 0xffffffff00000000ULL, e;
    long i, id;
    if ((o->nnode >= o->ncap || o->alen + n > o->acap || 2 * (o->nnode + 1) > o->tcap)
        && !grow(o, n))
        return -1;
    i = (long) ((hi >> 32) & (uint64_t) (o->tcap - 1));
    while ((e = o->slot[i])) {
        id = (long) (e & 0xffffffffULL) - 1;
        if ((e & 0xffffffff00000000ULL) == hi && o->len[id] == n
            && memcmp(o->arena + o->off[id], p, (size_t) n) == 0)
            return id;
        i = (i + 1) & (o->tcap - 1);
    }
    id = o->nnode++;
    memcpy(o->arena + o->alen, p, (size_t) n);
    o->off[id] = o->alen;
    o->len[id] = n;
    o->alen += n;
    o->slot[i] = hi | (uint64_t) (id + 1);
    memcpy(s->nbuf + s->nbytes, p, (size_t) n);
    s->nbuf[s->nbytes + n] = ' ';
    s->nbytes += n + 1;
    s->nnew++;
    return id;
}

/* the words of `t` (n bytes): the runs between blanks -- with `sep`
   between blanks, `(`, `)` and `,` -- at most `max` kept: their count, or
   max + 1 where there are more */
static long words(const char *t, long n, int sep, const char **w, long *wl, long max)
{
    long i = 0, k = 0;
    unsigned char stop = (unsigned char) (CB | (sep ? CS : 0));
    while (i < n) {
        long j;
        while (i < n && (CLASS[(unsigned char) t[i]] & stop)) i++;
        if (i >= n) break;
        j = i;
        while (j < n && !(CLASS[(unsigned char) t[j]] & stop)) j++;
        if (k == max) return max + 1;
        w[k] = t + i;
        wl[k++] = j - i;
        i = j;
    }
    return k;
}

/* `t` holds a character of one of the classes `mask`: 1 */
static int holds_class(const char *t, long n, unsigned char mask)
{
    long i;
    for (i = 0; i < n; i++) if (CLASS[(unsigned char) t[i]] & mask) return 1;
    return 0;
}

/* `number_of` of the word `w` (n bytes) through the value cache (its
   answer a function of the word's bytes alone: kept by the text, up to
   BR_VC_TEXT bytes, eight probes) */
static int cached_number(bulkread_own_t *o, const char *w, long n, double *v)
{
    long i, k;
    if (n > BR_VC_TEXT) return number_of(w, n, v);
    i = (long) ((uint64_t) name_hash(w, n) & (BR_VC_SLOTS - 1));
    for (k = 0; k < 8; k++, i = (i + 1) & (BR_VC_SLOTS - 1)) {
        char *at = o->vtext + i * BR_VC_TEXT;
        if (!o->vlen[i]) {
            o->vok[i] = number_of(w, n, &o->vval[i]);
            memcpy(at, w, (size_t) n);
            o->vlen[i] = n;
        } else if (o->vlen[i] != n || memcmp(at, w, (size_t) n) != 0) {
            continue;
        }
        *v = o->vval[i];
        return (int) o->vok[i];
    }
    return number_of(w, n, v);
}

/* `low` (n bytes) holds `pulse`: 1 */
static int has_pulse(const char *low, long n)
{
    long i;
    for (i = 0; i + 5 <= n; i++) if (memcmp(low + i, "pulse", 5) == 0) return 1;
    return 0;
}

/* the word `w` (n bytes) is `pulse`: 1 */
static int is_pulse(const char *w, long n) { return n == 5 && memcmp(w, "pulse", 5) == 0; }

/* the line's words and values for its kind (0 R, 1 C, 2 I, 3 V) from
   `low`, its lower-case text (`o`: the value cache): 1, or 0 not one of
   `_Take`'s forms */
static int read_form(bulkread_own_t *o, int kind, const char *low, long n, const char **w, long *wl,
                     double *v)
{
    long nw, k, first = 3;
    if (kind == 2) {
        if (!has_pulse(low, n) || holds_class(low, n, CA)) return 0;
        nw = words(low, n, 1, w, wl, 12);
        if (nw < 4 || nw > 12) return 0;
        if (!is_pulse(w[3], wl[3]) && cached_number(o, w[3], wl[3], &v[0])) first = 4;
        if (nw - first != 8 || !is_pulse(w[first], wl[first])) return 0;
        for (k = 0; k < 7; k++)
            if (!cached_number(o, w[first + 1 + k], wl[first + 1 + k], &v[k])) return 0;
    } else {
        if (holds_class(low, n, CS | CA)) return 0;
        if (words(low, n, 0, w, wl, 4) != 4 || !cached_number(o, w[3], wl[3], &v[0])) return 0;
        if ((kind == 0 && v[0] == 0.0) || (kind == 3 && v[0] != 0.0)) return 0;
    }
    for (k = 0; k < 3; k++) if (memchr(w[k], '.', (size_t) wl[k])) return 0;
    return 1;
}

/* `_Take` on the line `t` (n bytes, its blanks at either end gone): 1
   taken (into the run's outputs), 0 not (the Python reads it), -1 no
   memory.  `low` is n bytes of room. */
static int take(bulkread_t *s, bulkread_own_t *o, const char *t, long n, char *low)
{
    const char *w[13];
    long wl[13], k, a, b;
    double v[7];
    char head = lower(t[0]);
    int kind = head == 'r' ? 0 : head == 'c' ? 1 : head == 'i' ? 2 : (head == 'v' && s->shorts) ? 3 : -1;
    if (kind < 0) return 0;
    for (k = 0; k < n; k++) low[k] = lower(t[k]);
    if (!read_form(o, kind, low, n, w, wl, v)) return 0;
    if ((a = node_id(s, o, w[1], wl[1])) < 0 || (b = node_id(s, o, w[2], wl[2])) < 0) return -1;
    s->nh[s->nn++] = name_hash(w[0], wl[0]);
    if (kind == 0) {
        s->ra[s->nr] = a; s->rb[s->nr] = b; s->rv[s->nr++] = v[0];
    } else if (kind == 1) {
        s->ca[s->nc] = a; s->cb[s->nc] = b; s->cv[s->nc++] = v[0];
    } else if (kind == 3) {
        s->sa[s->ns] = a; s->sb[s->ns] = b; s->sh[s->ns++] = s->nh[s->nn - 1];
    } else {
        s->ia[s->ni] = a;
        s->ib[s->ni] = b;
        memcpy(s->iv + 7 * s->ni++, v, sizeof v);
        if (v[3] == 0.0 || v[4] == 0.0 || v[5] == 0.0 || v[6] == 0.0) s->zero_edges = 1;
    }
    return 1;
}

/* the reader's own state freed, the file closed */
static void own_free(bulkread_t *s)
{
    bulkread_own_t *o = s->own;
    if (!o) return;
    if (o->fh) fclose((FILE *) o->fh);
    free(o->buf);
    free(o->slot);
    free(o->off);
    free(o->len);
    free(o->arena);
    free(o->vtext);
    free(o->vlen);
    free(o->vval);
    free(o->vok);
    free(o);
    s->own = NULL;
}

/* BR_OPEN: the file opened and read once -- BR_OK (rewound, its `*COMP`
   candidates listed), BR_DECLINE (`why`; closed), BR_FAIL (closed) */
static long open_file(bulkread_t *s)
{
    bulkread_own_t *o = calloc(1, sizeof *o);
    long why;
    s->own = o;
    s->zero_edges = 0;
    if (!o) return BR_FAIL;
    o->tcap = 1 << 16;
    o->ncap = 1 << 15;
    o->acap = 1 << 20;
    o->buf = malloc(BR_BUF + BR_LINE_MAX);
    o->slot = calloc((size_t) o->tcap, sizeof *o->slot);
    o->off = malloc((size_t) o->ncap * sizeof *o->off);
    o->len = malloc((size_t) o->ncap * sizeof *o->len);
    o->arena = malloc((size_t) o->acap);
    o->vtext = malloc((size_t) BR_VC_SLOTS * BR_VC_TEXT);
    o->vlen = calloc(BR_VC_SLOTS, sizeof *o->vlen);
    o->vval = calloc(BR_VC_SLOTS, sizeof *o->vval);
    o->vok = calloc(BR_VC_SLOTS, sizeof *o->vok);
    o->fh = fopen(s->path, "rb");
    if (!o->buf || !o->slot || !o->off || !o->len || !o->arena || !o->vtext || !o->vlen || !o->vval
        || !o->vok || !o->fh) {
        own_free(s);
        return BR_FAIL;
    }
    why = precheck(s, o);
    if (why != BR_WHY_NONE) {
        s->why = why;
        own_free(s);
        return BR_DECLINE;
    }
    rewind((FILE *) o->fh);
    o->blen = o->bpos = o->eof = 0;
    s->lineno = 0;
    return BR_OK;
}

/* BR_RUN: the lines read on until one is handed back (BR_LINE), the run's
   room runs out (BR_FULL: checked before a line is read, so none is lost)
   or the file ends (BR_EOF); this run's outputs counted from 0 */
static long run(bulkread_t *s)
{
    bulkread_own_t *o = s->own;
    const char *line;
    long n;
    int st, got;
    s->nr = s->nc = s->ni = s->ns = s->nn = s->nnew = s->nbytes = 0;
    if (!o) return BR_FAIL;
    for (;;) {
        if (s->nn >= s->cap || s->nbytes + 2 * s->hbcap + 2 > s->nbcap) return BR_FULL;
        if ((st = next_line(o, &line, &n)) <= 0) return st < 0 ? BR_FAIL : BR_EOF;
        s->lineno++;
        if (s->title && s->lineno == 1) continue;
        strip(&line, &n);
        if (!n || line[0] == '*') continue;
        if (n > s->hbcap) return BR_FAIL;
        got = take(s, o, line, n, s->hbuf);
        if (got < 0) return BR_FAIL;
        if (got) continue;
        memcpy(s->hbuf, line, (size_t) n);
        s->hlen = n;
        s->hline = s->lineno;
        return BR_LINE;
    }
}

/* the entry (contract: bulkread.h) */
long pcx_bulkread(bulkread_t *s)
{
    if (s->mode == BR_OPEN) return open_file(s);
    if (s->mode == BR_RUN) return run(s);
    own_free(s);
    return BR_EOF;
}
