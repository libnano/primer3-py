/*
 * Primer3's masker.c includes <unistd.h>, which the Microsoft C compiler does
 * not have. It uses nothing from it on Windows, so an empty file is enough.
 * Only the Windows build has this directory in its include path.
 */
