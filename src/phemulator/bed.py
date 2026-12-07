"""BED region file reading."""


def read_bed_file(path, chromosome="all"):
    """Read a 4-column tab-separated BED file (chr, start, stop, name).

    Args:
        path: BED file path.
        chromosome: keep only this chromosome, or "all".

    Returns:
        list of region dicts with counters used by ``validate_regions``.
    """
    regions = []
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 4:
                continue
            chrom, start, stop, name = fields
            if chromosome == "all" or chrom == chromosome:
                regions.append({"chromosome": chrom, "start": int(start), "stop": int(stop),
                                "region_name": name, "num_rare": 0, "num_common": 0,
                                "is_valid": "no"})
    return regions
