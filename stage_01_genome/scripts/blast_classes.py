"""The class of a BLAST match, from BLAST's own labels of the subject's organism. Used by
unmapped_contig_names.py and unmapped_left_sample.py.

  plant            every group of the subject (sblastnames) is one of the plant groups
  fungus           a group's name holds "fungi", or is one of FUNGUS_GROUPS (BLAST's names of the
                   fungal groups that do not have the word)
  bacterium, archaeon, virus   by kingdom (sskingdoms)
  other eukaryote  another group of kingdom Eukaryota (animals, protists, ...)
  other            none of these (for example a subject without an organism)
"""

CLASSES = ("plant", "fungus", "bacterium", "archaeon", "virus", "other eukaryote", "other")
FUNGUS_GROUPS = {"budding yeasts & allies", "chytrids & allies", "microsporidians", "glomeromycetes"}
BY_KINGDOM = {"Bacteria": "bacterium", "Archaea": "archaeon", "Viruses": "virus", "Eukaryota": "other eukaryote"}


def class_of(group, kingdom, plant_groups):
    groups = [g for g in str(group).split(";") if g]
    if groups and all(g in plant_groups for g in groups):
        return "plant"
    if any("fungi" in g or g in FUNGUS_GROUPS for g in groups):
        return "fungus"
    return BY_KINGDOM.get(str(kingdom).split(";")[0], "other")
