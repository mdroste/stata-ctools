/* The C library functions Stata calls (see ctools_stata_math.h). */
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE /* dl_iterate_phdr */
#endif
#include "ctools_stata_math.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* The functions, in the order of their CTOOLS_M_* bits. */
static const char *const csm_names[] = {"exp",  "log", "expm1", "log1p", "sin",
                                        "cos",  "atan", "atan2", "sinh", "cosh"};
enum
{
    CSM_COUNT = sizeof(csm_names) / sizeof(*csm_names)
};

static unsigned csm_lookup(const char *name)
{
    for (int k = 0; k < CSM_COUNT; k++)
        if (!strcmp(name, csm_names[k]))
            return 1u << k;
    return 0;
}

/* ---- Windows: Stata's import table --------------------------------------- */

/* The Universal C runtime (directly or through its api-ms-win-crt-math
 * API set) and the older Microsoft runtimes. */
static int csm_crt(const char *dll)
{
    static const char *const prefix[] = {"api-ms-win-crt-math-", "ucrtbase", "msvcr"};
    for (size_t k = 0; k < sizeof(prefix) / sizeof(*prefix); k++)
    {
        size_t n = strlen(prefix[k]), i = 0;
        while (i < n && dll[i] && (dll[i] | 0x20) == prefix[k][i])
            i++;
        if (i == n)
            return 1;
    }
    return 0;
}

static uint16_t csm_u16(const unsigned char *p)
{
    return (uint16_t)(p[0] | p[1] << 8);
}
static uint32_t csm_u32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}
static uint64_t csm_u64(const unsigned char *p)
{
    return csm_u32(p) | (uint64_t)csm_u32(p + 4) << 32;
}

/* The PE32+ image loaded at base (headers and sections at their relative
 * addresses): each function it imports by name from a Microsoft C runtime,
 * and the address its import slot holds, the function the image calls. Read
 * byte by byte, so that tests build images on any platform. */
unsigned ctools_stata_math_pe_imports(const unsigned char *base, void **slot)
{
    if (csm_u16(base) != 0x5A4D) /* MZ */
        return 0;
    const unsigned char *nt = base + csm_u32(base + 0x3C);
    const unsigned char *opt = nt + 24;
    if (csm_u32(nt) != 0x00004550 || csm_u16(opt) != 0x20B || csm_u32(opt + 108) < 2)
        return 0; /* PE32+ with an import directory entry */
    const uint32_t imports = csm_u32(opt + 112 + 8);
    if (!imports)
        return 0;
    unsigned found = 0;
    for (const unsigned char *d = base + imports; csm_u32(d + 12); d += 20)
    {
        const uint32_t names = csm_u32(d), bound = csm_u32(d + 16);
        if (!names || !bound || !csm_crt((const char *)(base + csm_u32(d + 12))))
            continue;
        for (size_t k = 0;; k++)
        {
            const uint64_t entry = csm_u64(base + names + 8 * k);
            if (!entry)
                break;
            if (entry >> 63) /* by ordinal */
                continue;
            const unsigned bit = csm_lookup((const char *)(base + (uint32_t)entry + 2));
            const uint64_t address = csm_u64(base + bound + 8 * k);
            if (bit && address)
            {
                int i = 0;
                while (!(bit >> i & 1u))
                    i++;
                slot[i] = (void *)(uintptr_t)address;
                found |= bit;
            }
        }
    }
    return found;
}

#if defined(_WIN32)
#include <windows.h>

ctools_math1 ctools_m_exp = exp, ctools_m_log = log, ctools_m_expm1 = expm1,
             ctools_m_log1p = log1p, ctools_m_sin = sin, ctools_m_cos = cos, ctools_m_atan = atan,
             ctools_m_sinh = sinh, ctools_m_cosh = cosh;
ctools_math2 ctools_m_atan2 = atan2;

static unsigned csm_probe(void)
{
    void *slot[CSM_COUNT] = {0};
    unsigned found =
        ctools_stata_math_pe_imports((const unsigned char *)GetModuleHandleW(NULL), slot);
#define CSM_SET(var, k, type)                                                                     \
    if (found >> (k) & 1u)                                                                         \
    var = (type)slot[k]
    CSM_SET(ctools_m_exp, 0, ctools_math1);
    CSM_SET(ctools_m_log, 1, ctools_math1);
    CSM_SET(ctools_m_expm1, 2, ctools_math1);
    CSM_SET(ctools_m_log1p, 3, ctools_math1);
    CSM_SET(ctools_m_sin, 4, ctools_math1);
    CSM_SET(ctools_m_cos, 5, ctools_math1);
    CSM_SET(ctools_m_atan, 6, ctools_math1);
    CSM_SET(ctools_m_atan2, 7, ctools_math2);
    CSM_SET(ctools_m_sinh, 8, ctools_math1);
    CSM_SET(ctools_m_cosh, 9, ctools_math1);
#undef CSM_SET
    return found;
}

#elif defined(__linux__)
/* ---- Linux: Stata's undefined dynamic symbols ----------------------------- */
#include <elf.h>
#include <fcntl.h>
#include <link.h>
#include <unistd.h>

static int csm_read(int fd, void *buffer, size_t size, uint64_t offset)
{
    return pread(fd, buffer, size, (off_t)offset) == (ssize_t)size;
}

/* The functions the ELF file at path imports (undefined in .dynsym). */
static unsigned csm_elf_imports(const char *path)
{
    unsigned found = 0;
    int fd = open(path, O_RDONLY);
    if (fd < 0)
        return 0;
    Elf64_Ehdr eh;
    Elf64_Shdr *sh = NULL;
    Elf64_Sym *sym = NULL;
    char *str = NULL;
    if (!csm_read(fd, &eh, sizeof(eh), 0) || memcmp(eh.e_ident, ELFMAG, SELFMAG) ||
        eh.e_ident[EI_CLASS] != ELFCLASS64 || eh.e_shentsize != sizeof(Elf64_Shdr) ||
        !eh.e_shnum)
        goto done;
    sh = (Elf64_Shdr *)malloc((size_t)eh.e_shnum * sizeof(Elf64_Shdr));
    if (!sh || !csm_read(fd, sh, (size_t)eh.e_shnum * sizeof(Elf64_Shdr), eh.e_shoff))
        goto done;
    for (int i = 0; i < eh.e_shnum && !found; i++)
    {
        if (sh[i].sh_type != SHT_DYNSYM || sh[i].sh_entsize != sizeof(Elf64_Sym) ||
            sh[i].sh_link >= eh.e_shnum || sh[i].sh_size > ((uint64_t)1 << 28) ||
            sh[sh[i].sh_link].sh_size > ((uint64_t)1 << 28))
            continue;
        const Elf64_Shdr *strings = &sh[sh[i].sh_link];
        size_t nsym = (size_t)(sh[i].sh_size / sizeof(Elf64_Sym)), nstr = (size_t)strings->sh_size;
        sym = (Elf64_Sym *)malloc(nsym * sizeof(Elf64_Sym) + 1);
        str = (char *)malloc(nstr + 1);
        if (!sym || !str || !csm_read(fd, sym, nsym * sizeof(Elf64_Sym), sh[i].sh_offset) ||
            !csm_read(fd, str, nstr, strings->sh_offset))
            goto done;
        str[nstr] = 0;
        for (size_t s = 0; s < nsym; s++)
            if (sym[s].st_shndx == SHN_UNDEF && sym[s].st_name < nstr)
                found |= csm_lookup(str + sym[s].st_name);
    }
done:
    free(sym);
    free(str);
    free(sh);
    close(fd);
    return found;
}

/* The main program (listed first, without a name) and libstata objects. */
static int csm_object(struct dl_phdr_info *info, size_t size, void *data)
{
    unsigned *found = (unsigned *)data;
    static int main_seen = 0;
    (void)size;
    const char *name = info->dlpi_name;
    if (!name || !*name)
    {
        if (!main_seen)
            *found |= csm_elf_imports("/proc/self/exe");
        main_seen = 1;
        return 0;
    }
    const char *base = strrchr(name, '/');
    base = base ? base + 1 : name;
    if (!strncmp(base, "libstata", 8))
        *found |= csm_elf_imports(name);
    return 0;
}

static unsigned csm_probe(void)
{
    unsigned found = 0;
    dl_iterate_phdr(csm_object, &found);
    return found;
}

#else
static unsigned csm_probe(void) { return 0; }
#endif

int ctools_stata_math_have(unsigned mask)
{
#if defined(CTOOLS_STATA_MATH_ALL) || defined(__APPLE__)
    (void)mask;
    (void)csm_lookup;
    (void)csm_probe;
    return 1;
#else
    static int probed = 0;
    static unsigned found = 0;
    if (!probed)
    {
        found = csm_probe();
        probed = 1;
    }
    return (found & mask) == mask;
#endif
}
