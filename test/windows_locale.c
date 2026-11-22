/* SPDX-License-Identifier: MIT */
/* Keep libgfortran's saved numeric locale valid across Windows CRT calls.
 * The non-POSIX locale path saves the pointer returned by setlocale(...,
 * NULL), then changes the locale.  The CRT may invalidate that pointer.
 * This test-only adapter copies query results before the next CRT call.
 * Locate the real implementation in the same CRT that supplies localeconv.
 */
#if defined(_WIN32) && defined(__GNUC__)
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

extern void *(__cdecl *__imp_localeconv)(void);
typedef char *(__cdecl *locale_function)(int, const char *);

char *__cdecl setlocale(int category, const char *locale)
{
    static __thread char *saved;
    static __thread size_t capacity;
    static __thread locale_function real_setlocale;
    char *value;
    size_t required;
    char *replacement;

    if (real_setlocale == NULL) {
        HMODULE crt;
        union {
            FARPROC address;
            locale_function function;
        } entry;
        if (!GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                              GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                              (const char *)(uintptr_t)__imp_localeconv, &crt))
            abort();
        entry.address = GetProcAddress(crt, "setlocale");
        if (entry.address == NULL)
            abort();
        real_setlocale = entry.function;
    }
    value = real_setlocale(category, locale);

    if (locale != NULL || value == NULL)
        return value;
    required = strlen(value) + 1;
    if (required > capacity) {
        replacement = realloc(saved, required);
        if (replacement == NULL)
            abort();
        saved = replacement;
        capacity = required;
    }
    memcpy(saved, value, required);
    return saved;
}
#endif
