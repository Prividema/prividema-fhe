#ifndef PVDA_COMMON_API_H
#define PVDA_COMMON_API_H

/**
 * @file api.h
 *
 * @brief Marks the functions exported by the library.
 */

/**
 * @def PVDA_API
 * @brief Precedes the declaration of every public function.
 *
 * PVDA_SHARED_LIBRARY is defined by the CMake target when the library is shared.
 */
#if defined(_WIN32) && defined(PVDA_SHARED_LIBRARY)
#if defined(PVDA_BUILDING_LIBRARY)
#define PVDA_API __declspec(dllexport)
#else
#define PVDA_API __declspec(dllimport)
#endif
#elif defined(__GNUC__)
#define PVDA_API __attribute__((visibility("default")))
#else
#define PVDA_API
#endif

#endif
