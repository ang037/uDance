def strip_copy_suffix(name: str) -> str:
    """Strip trailing _N suffix iff N is a pure integer.

    Examples:
        SpeciesA_2      -> SpeciesA
        SpeciesA_10     -> SpeciesA
        Bacillus_subtilis -> Bacillus_subtilis  (suffix not pure int)
        SpeciesA        -> SpeciesA             (no underscore)
    """
    idx = name.rfind('_')
    if idx != -1 and name[idx + 1:].isdigit():
        return name[:idx]
    return name
