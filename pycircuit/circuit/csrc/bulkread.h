/* bulkread.h -- the bulk import's plain lines read in C: the interface
 * `_bulkread_c` loads bulkread.c through.  cffi lays the structs out from
 * this text and bulkread.c includes it, so the compiler checks the entry
 * against it.
 *
 * WHO SETS WHAT.  `_bulkread_c.open` makes one struct for the netlist's
 * top file read under `spice_import`'s bulk take: `path`, `title`,
 * `shorts`, the capacities and every output buffer (numpy arrays it
 * keeps), then calls the entry with `mode` BR_OPEN (the file read once:
 * declined, or its `*COMP` candidates listed), BR_RUN until BR_EOF (each run's
 * takes, or a line handed back), BR_CLOSE.  pcx_bulkread writes the OUT
 * fields; the OWN ones are its own. */

/* the reader's own state (`own`): the file, its buffer, the node table */
typedef struct {
    void *fh;               /* the file (a FILE *) */
    char *buf;              /* BR_BUF + BR_LINE_MAX: the bytes read */
    long blen, bpos;        /* the bytes held, the next line's start */
    long eof;               /* 1: the file read to its end */
    uint64_t *slot;         /* tcap: a node's name's hash's high half and its id + 1
                               (the low half), at that half's low bits; 0 empty */
    long tcap;              /* the table's slots, a power of two */
    int64_t *off;           /* ncap: its name's offset in `arena` */
    int64_t *len;           /* ncap: its name's length */
    long nnode, ncap;       /* the nodes, the arrays' capacity */
    char *arena;            /* acap: the nodes' names back to back */
    long alen, acap;        /* the arena's bytes, its capacity */
    char *vtext;            /* BR_VC_SLOTS x BR_VC_TEXT: a value word's text, by its hash */
    int64_t *vlen;          /* BR_VC_SLOTS: its length, 0 an empty slot */
    double *vval;           /* BR_VC_SLOTS: `number_of`'s value of it */
    int64_t *vok;           /* BR_VC_SLOTS: `number_of`'s answer, 1 a number */
} bulkread_own_t;

typedef struct {
    long mode;              /* IN: what this call does (enum br_mode) */
    const char *path;       /* IN: the file */
    long title;             /* IN: 1 -- its first line is the title, not read */
    long shorts;            /* IN: 1 -- a 0 V source's line taken too (merge_shorts) */
    long cap;               /* IN: a run's takes at most; BR_OPEN's `*COMP` candidates at most */
    long nbcap;             /* IN: `nbuf`'s bytes */
    long hbcap;             /* IN: `hbuf`'s bytes: a line's at most (a longer one declines) */

    /* OUT, a run's takes in the file's order, each kind's own (cap each):
       its two nodes' ids, its values (a pulse's seven as written, 7 cap);
       every take's name's hash in order (`nh`), a 0 V source's again (`sh`) */
    int64_t *ra, *rb;
    double *rv;
    int64_t *ca, *cb;
    double *cv;
    int64_t *ia, *ib;
    double *iv;
    int64_t *sa, *sb;
    int64_t *nh;
    int64_t *sh;
    long nr, nc, ni, ns, nn;  /* OUT: this run's resistors, capacitors,
                                 pulse sources, 0 V sources, hashes */
    long zero_edges;        /* OUT, kept: a pulse with an edge of 0 taken */

    /* OUT, the nodes first seen this run, in id order: their names, each
       followed by a blank (nbcap) */
    char *nbuf;
    long nnew, nbytes;

    /* OUT, a line handed back (BR_LINE): its text without its blanks at
       either end (hbcap), its line's number */
    char *hbuf;
    long hlen, hline;

    /* OUT, BR_OPEN's: the lines `_COMP` could match (blanks, `*`, blanks,
       `comp` in any case) as read, back to back in `stbuf` (4 hbcap), each
       one's length and number (cap) */
    char *stbuf;
    int64_t *stlen, *stline;
    long nst;

    long why;               /* OUT, BR_DECLINE: why (enum br_why) */
    long lineno;            /* OWN: the physical lines read */
    bulkread_own_t *own;    /* OWN: the reader's state, NULL when closed */
} bulkread_t;
long pcx_bulkread(bulkread_t *s);

enum br_mode { BR_OPEN = 1, BR_RUN = 2, BR_CLOSE = 3 };
/* pcx_bulkread's result */
enum br_status {
    BR_OK = 1,              /* BR_OPEN: the file is the C's */
    BR_DECLINE = 2,         /* BR_OPEN: the Python reads the file (`why`) */
    BR_LINE = 3,            /* BR_RUN: a line handed back, the run's takes before it */
    BR_FULL = 4,            /* BR_RUN: the run's buffers full: take them, call again */
    BR_EOF = 5,             /* BR_RUN: the file read; BR_CLOSE: closed */
    BR_FAIL = 6             /* no memory, or the file unreadable */
};
/* why BR_OPEN declined */
enum br_why {
    BR_WHY_NONE = 0, BR_WHY_BYTE = 1, BR_WHY_COMMENT = 2, BR_WHY_CONT = 3,
    BR_WHY_DIRECTIVE = 4, BR_WHY_LONG = 5, BR_WHY_STARS = 6
};
/* the reader's buffer: its bytes read at a time, a line's at most; the
   value cache's slots and a text's bytes at most */
enum br_sizes { BR_BUF = 1048576, BR_LINE_MAX = 65536, BR_VC_SLOTS = 4096, BR_VC_TEXT = 32 };
