/*
 * ctools_fpenv.c - x87 precision of worker threads (Windows GCC)
 *
 * MinGW-w64's exp(), log() and related functions evaluate on the x87 unit,
 * so the last bit of their result depends on the x87 precision control.
 * Stata's thread runs with the Windows default control word, 0x027F
 * (53-bit precision, round to nearest, exceptions masked). If a worker ran
 * at 64-bit precision (0x037F, what MinGW's bare-fninit _fpreset() selects),
 * its exp() would differ in the last bit from the calling thread's for about
 * one argument in six, and the bootstrap, which hands replicates to threads
 * dynamically, would change from run to run and with threads().
 *
 * What keeps workers at 53 bits today is winpthreads, under libgomp and the
 * ctools thread pool: pthread_create saves the creator's FP environment
 * (fegetenv) and the new thread restores it (fesetenv), which calls
 * _fpreset() only for FE_DFL_ENV. Every thread therefore inherits Stata's
 * 0x027F. A thread Windows creates directly also starts in that state.
 *
 * The _fpreset() below is only a fallback for a winpthreads that calls
 * _fpreset() at thread start. It is not a guarantee: the Windows link
 * (-flto, --gc-sections) currently drops it in favor of MinGW's archive
 * member, so the shipped plugin does not contain it. What checks the
 * behavior is tests/stata/commands/cppmlhdfe/bootstrap.do, which compares
 * draws(fast) bootstrap results with threads(1) exactly on each platform.
 */
#if defined(_WIN32) && defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))

void _fpreset(void);

__attribute__((used)) void _fpreset(void)
{
    const unsigned short control = 0x027F;
    __asm__ __volatile__("fninit\n\tfldcw %0" : : "m"(control));
}

#else
typedef int ctools_fpenv_unused; /* ISO C wants a declaration in every file */
#endif
