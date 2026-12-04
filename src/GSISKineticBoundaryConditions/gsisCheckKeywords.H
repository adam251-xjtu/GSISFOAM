#ifndef gsisCheckKeywords_H
#define gsisCheckKeywords_H

#include "dictionary.H"
#include <initializer_list>

namespace Foam
{

// A positive list prevents obsolete controls from being silently ignored.
inline void gsisCheckKeywords
(
    const dictionary& controls,
    std::initializer_list<const char*> supported
)
{
    for (const word& key : controls.toc())
    {
        if (key == "FoamFile") continue;
        bool valid = false;
        for (const char* candidate : supported)
            if (key == candidate) { valid = true; break; }
        if (!valid)
            FatalIOErrorInFunction(controls)
                << "Unsupported keyword " << key << " in " << controls.name()
                << ". Use the documented GSISOpenFOAM interface."
                << exit(FatalIOError);
    }
}

}
#endif
