// Minimal read-only VDB ABI fixture for CLI tests without a toolkit or network.
// Each spot contains a technical segment between the two biological reads.
#include <stdint.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdarg.h>
#include <string.h>

typedef const void *Handle;
static char bases[250], quality[250], mode[16];
static char orphan_spots[180][250];
static const uint32_t r2_only[] = {0, 2, 124};
static const uint32_t starts[] = {0, 124, 126}, lengths[] = {124, 2, 124};
static const uint8_t technical[] = {0, 0, 0};
static const uint8_t types[] = {3, 0, 5}, singleton[] = {1, 0, 0}, three[] = {1, 1, 1};

static uint64_t parser = 2;
static int config_refs, drift_pass;
static bool remote_disabled, manager_offline;

uint32_t KConfigMake(void **out, Handle dir) {
    *out = &parser;
    ++config_refs;
    return 0;
}
#ifdef TEST_SCHEMA_CONFIG
uint32_t KConfigReadU64(Handle cfg, const char *key, uint64_t *value) {
    if (strcmp(key, "vdb/schema/version")) return 1;
    *value = parser;
    return 0;
}
#endif
#ifndef TEST_NO_OFFLINE
uint32_t KConfigReadBool(Handle cfg, const char *key, bool *value) {
    if (strcmp(key, "/repository/remote/disabled")) return 1;
    *value = remote_disabled;
    return 0;
}
#endif
uint32_t KConfigWriteString(void *cfg, const char *key, const char *value) {
    if (!strcmp(key, "/repository/remote/disabled")) {
        remote_disabled = !strcmp(value, "true");
        return 0;
    }
    if (strcmp(key, "vdb/schema/version")) return 1;
    if (!strcmp(value, "1")) parser = 1;
    else if (!strcmp(value, "2")) parser = 2;
    else return 1;
    return 0;
}
uint32_t KConfigRelease(Handle cfg) {
    if (!--config_refs) remote_disabled = false;
    return 0;
}

uint32_t VDBManagerMakeRead(Handle *out, Handle wd) {
    manager_offline = remote_disabled;
    *out = mode;
    return 0;
}

uint32_t VDBManagerOpenTableRead(Handle m, Handle *out, Handle schema, const char *fmt, ...) {
    va_list args;
    va_start(args, fmt);
    const char *path = va_arg(args, const char *);
    va_end(args);
    FILE *f = fopen(path, "rb");
    if (!f) return 1;
    size_t n = fread(mode, 1, sizeof(mode) - 1, f);
    fclose(f);
    mode[n] = 0;
    if (!strcmp(mode, "database")) return 2;
    if (strstr(path, "SRR123456.sra") && strcmp(mode, "abcdef")) return 3;
    *out = mode;
    return 0;
}

uint32_t VDBManagerOpenDBRead(Handle m, Handle *out, Handle schema, const char *fmt, ...) {
    if (strcmp(mode, "database")) return 1;
    *out = mode;
    return 0;
}
uint32_t VDatabaseOpenTableRead(Handle db, Handle *out, const char *name, ...) {
    if (strcmp(name, "SEQUENCE")) return 1;
    *out = mode;
    return 0;
}
uint32_t VTableCreateCachedCursorRead(Handle table, Handle *out, size_t capacity) {
    FILE *f = fopen("bases", "rb");
    if (!f) return 1;
    int orphans = !strcmp(mode, "orphans");
    size_t expected = orphans ? sizeof(orphan_spots) : sizeof(bases);
    size_t n = fread(orphans ? orphan_spots[0] : bases, 1, expected, f);
    fclose(f);
    if (n != expected) return 2;
    // Stable archive and lengths, different decoded bases on replay.
    if (!strcmp(mode, "longdrift") && drift_pass++ > 0) {
        char first = bases[0];
        bases[0] = bases[3];
        bases[3] = first;
    }
    memset(quality, 'I', sizeof(quality));
    *out = mode;
    return 0;
}
uint32_t VCursorAddColumn(Handle c, uint32_t *idx, const char *fmt, ...) {
    const char *cols[] = {"(INSDC:dna:text)READ", "(INSDC:quality:text:phred_33)QUALITY",
                          "READ_START", "READ_LEN", "READ_TYPE"};
    va_list args;
    va_start(args, fmt);
    const char *name = va_arg(args, const char *);
    va_end(args);
    for (int i = 0; i < 5; ++i) {
        if (!strcmp(name, cols[i])) {
            *idx = i + 1;
            return 0;
        }
    }
    return 1;
}
uint32_t VCursorOpen(Handle c) {
#ifdef TEST_SCHEMA_CONFIG
    FILE *log = fopen("parsers", "a");
    if (!log) return 1;
    fputc('0' + parser, log);
    fclose(log);
    if (parser == 1 && (!strcmp(mode, "v2") || !strcmp(mode, "external"))) return 2;
#endif
    return 0;
}
uint32_t VCursorIdRange(Handle c, uint32_t idx, int64_t *first, uint64_t *count) {
    *first = 42;
    *count = !strcmp(mode, "orphans") ? 180 :
             !strcmp(mode, "many") ? 400000 : !strcmp(mode, "mixed") ? 9 : 8;
    return 0;
}
// Columns change blocks at different boundaries. Require one request at
// each boundary and a release before loading the next block.
typedef struct {
    uint32_t idx;
    int64_t first;
    int live;
} Blob;
static Blob blobs[6];

uint32_t VCursorGetBlobDirect(Handle c, Handle *out, int64_t row, uint32_t idx) {
#ifdef TEST_SCHEMA_CONFIG
    if (parser != 2 || config_refs != (int)manager_offline) return 4;
#endif
    // Simulate a reference needed only when decoding the READ column.
    if (idx == 1 && !strcmp(mode, "external")) {
        if (manager_offline && remote_disabled) return 5;
        FILE *log = fopen("remote-request", "a");
        if (!log) return 6;
        fputc('R', log);
        fclose(log);
    }
    if (idx < 1 || idx > 5 || (row - 42) % (idx + 1)) return 1;
    if (blobs[idx].live || (idx == 2 && !strncmp(mode, "long", 4))) return 2;
    if (row > 42 && !strcmp(mode, "load_error")) return 3;
    blobs[idx] = (Blob){idx, row, 1};
    *out = &blobs[idx];
    return 0;
}
uint32_t VBlobIdRange(Handle h, int64_t *first, uint64_t *count) {
    const Blob *b = h;
    *first = b->first;
    *count = !strcmp(mode, "empty_block") ? 0 : b->idx + 1;
    return 0;
}
uint32_t VBlobRelease(Handle h) {
    const Blob *b = h;
    if (b) blobs[b->idx].live = 0;
    return 0;
}
uint32_t VBlobCellData(Handle h, int64_t row, uint32_t *bits, Handle *base,
                       uint32_t *offset, uint32_t *len) {
    const Blob *b = h;
    uint32_t idx = b->idx;
    if (!b->live || row < b->first || row > b->first + idx) return 7;
    if (row == 49 && !strcmp(mode, "late")) return 8;
    *offset = 0;
    *bits = idx == 3 || idx == 4 ? 32 : 8;
    *len = idx <= 2 ? sizeof(bases) : 3;
    if (!strcmp(mode, "orphans")) {
        if (row < 42 || row >= 42 + 180) return 9;
        Handle cells[] = {NULL, orphan_spots[row - 42], quality, starts,
                          row < 42 + 30 ? lengths : r2_only, types};
        *base = cells[idx];
        return 0;
    }
    switch (idx) {
        case 1: *base = bases; break;
        case 2: *base = quality; if (!strcmp(mode, "short")) --*len; break;
        case 3: *base = starts; break;
        case 4: *base = lengths; if (!strcmp(mode, "width")) *bits = 8; break;
        case 5: if (!strcmp(mode, "many")) {
                    // Cross the sampling and batch boundaries with mixed spots.
                    // Don't skip a READ or QUALITY block boundary (2 or 3 rows).
                    *base = (row - 42) % 6 == 1 ? technical
                          : (row - 42) % 6 == 2 ? singleton : types;
                    break;
                }
                *base = !strcmp(mode, "prefix") && row == 43 ? technical
                      : !strcmp(mode, "prefix") && (row == 47 || row == 49) ? singleton
                      : row == 50 || !strncmp(mode, "long", 4) ? singleton
                      : !strcmp(mode, "three") ? three : types; break;
        default: return 1;
    }
    return 0;
}
uint32_t VCursorRelease(Handle h) { return 0; }
uint32_t VTableRelease(Handle h) { return 0; }
uint32_t VDatabaseRelease(Handle h) { return 0; }
uint32_t VDBManagerRelease(Handle h) { return 0; }
