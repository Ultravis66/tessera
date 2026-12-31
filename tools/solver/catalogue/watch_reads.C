// Copyright (C) 2026 Mitchell Stolk
// SPDX-License-Identifier: GPL-3.0-or-later
// Notes which keywords OpenFOAM looks for in its dictionaries: loaded before libOpenFOAM (LD_PRELOAD), it stands in front of
// dictionary::lookupEntryPtr and dictionary::found and writes a line "dictionary<tab>keyword<tab>found" for each question
// into the file named by WATCH_READS. It changes nothing else.
#include "dictionary.H"
#include <dlfcn.h>
#include <cstdio>
#include <cstdlib>

namespace
{
    FILE* file()
    {
        static FILE* f = getenv("WATCH_READS") ? fopen(getenv("WATCH_READS"), "a") : nullptr;
        return f;
    }

    void note(const Foam::dictionary& d, const Foam::word& k, const bool yes)
    {
        if (FILE* f = file())
        {
            fprintf(f, "%s\t%s\t%d\n", d.name().c_str(), k.c_str(), int(yes));
            fflush(f);
        }
    }
}

const Foam::entry* Foam::dictionary::lookupEntryPtr
(
    const word& k, bool recursive, bool patternMatch
) const
{
    typedef const entry* (*fn)(const dictionary*, const word&, bool, bool);
    static fn next = fn(dlsym(RTLD_NEXT, "_ZNK4Foam10dictionary14lookupEntryPtrERKNS_4wordEbb"));
    const entry* e = next(this, k, recursive, patternMatch);
    note(*this, k, e);
    return e;
}

Foam::entry* Foam::dictionary::lookupEntryPtr
(
    const word& k, bool recursive, bool patternMatch
)
{
    typedef entry* (*fn)(dictionary*, const word&, bool, bool);
    static fn next = fn(dlsym(RTLD_NEXT, "_ZN4Foam10dictionary14lookupEntryPtrERKNS_4wordEbb"));
    entry* e = next(this, k, recursive, patternMatch);
    note(*this, k, e);
    return e;
}

bool Foam::dictionary::found
(
    const word& k, bool recursive, bool patternMatch
) const
{
    typedef bool (*fn)(const dictionary*, const word&, bool, bool);
    static fn next = fn(dlsym(RTLD_NEXT, "_ZNK4Foam10dictionary5foundERKNS_4wordEbb"));
    const bool yes = next(this, k, recursive, patternMatch);
    note(*this, k, yes);
    return yes;
}
