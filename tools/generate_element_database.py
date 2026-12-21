from pathlib import Path
import math
import sys

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "raw" / "mass.mas26.txt"
OUTPUT = ROOT / "src" / "core" / "element_database_data.inc"
MIN_Z = 1
MAX_Z = 26
EXPECTED_RECORDS = 586
EXPECTED_ESTIMATED = 132

def parse_integer(field, name, line_number):
    raw = field.strip()
    try:
        return int(raw)
    except ValueError:
        raise ValueError(
            f"Invalid {name} at line {line_number}: {raw!r}"
        )
def parse_numeric(field, name, line_number):
    raw = field.strip()
    if not raw:
        raise ValueError(f"Empty {name} at line {line_number}")
    if "*" in raw:
        return None, False
    estimated = "#" in raw
    normalized = raw.replace("#", ".")
    try:
        value = float(normalized)
    except ValueError:
        raise ValueError(
            f"Invalid {name} at line {line_number}: {raw!r}"
        )
    if not math.isfinite(value):
        raise ValueError(
            f"Non-finite {name} at line {line_number}"
        )
    return value, estimated
def parse_record(line, line_number):
    if len(line) < 19:
        return None
    try:
        neutron_excess = parse_integer(
            line[1:4], "N-Z", line_number
        )
        neutron_count = parse_integer(
            line[4:9], "N", line_number
        )
        proton_count = parse_integer(
            line[9:14], "Z", line_number
        )
        mass_number = parse_integer(
            line[14:19], "A", line_number
        )
    except ValueError:
        return None
    if not MIN_Z <= proton_count <= MAX_Z:
        return None
    if neutron_count < 0 or mass_number <= 0:
        raise ValueError(
            f"Invalid isotope numbers at line {line_number}"
        )
    if neutron_excess != neutron_count - proton_count:
        raise ValueError(
            f"Invalid N-Z at line {line_number}"
        )
    if mass_number != proton_count + neutron_count:
        raise ValueError(
            f"Invalid A != Z + N at line {line_number}"
        )
    if len(line) < 113:
        raise ValueError(
            f"Truncated atomic mass fields at line {line_number}"
        )
    mass_whole = line[96:99].strip()
    mass_fraction = line[100:113].strip()
    uncertainty_field = line[113:125]
    mass_raw = mass_whole + mass_fraction
    mass_micro_u, mass_estimated = parse_numeric(
        mass_raw, "atomic mass", line_number
    )
    uncertainty_micro_u, uncertainty_estimated = parse_numeric(
        uncertainty_field, "atomic mass uncertainty", line_number
    )
    mass = (
        mass_micro_u * 1e-6
        if mass_micro_u is not None
        else None
    )
    uncertainty = (
        uncertainty_micro_u * 1e-6
        if uncertainty_micro_u is not None
        else None
    )
    has_mass = mass is not None
    has_uncertainty = uncertainty is not None
    if has_mass and mass <= 0.0:
        raise ValueError(
            f"Invalid atomic mass at line {line_number}: {mass}"
        )
    if has_uncertainty and uncertainty < 0.0:
        raise ValueError(
            f"Invalid uncertainty at line {line_number}: {uncertainty}"
        )
    if not has_uncertainty:
        uncertainty = 0.0
    if not has_mass:
        mass = 0.0
        source = "MassSource::SemiEmpirical"
    elif mass_estimated:
        source = "MassSource::Estimated"
    else:
        source = "MassSource::Evaluated"
    return (
        proton_count,
        neutron_count,
        mass_number,
        mass,
        uncertainty,
        source,
        has_mass,
        has_uncertainty
    )
def format_double(value):
    return format(value, ".17g")
def main():
    if not SOURCE.is_file():
        raise FileNotFoundError(
            f"AME source not found: {SOURCE}"
        )
    records = []
    seen = set()
    with SOURCE.open("r", encoding="ascii") as file:
        for line_number, line in enumerate(file, 1):
            record = parse_record(
                line.rstrip("\r\n"),
                line_number
            )
            if record is None:
                continue
            z, n = record[0], record[1]
            key = (z, n)
            if key in seen:
                raise ValueError(
                    f"Duplicate isotope Z={z}, N={n}"
                )
            seen.add(key)
            records.append(record)
    records.sort(key=lambda item: (item[0], item[1]))
    evaluated_count = sum(
        r[5] == "MassSource::Evaluated"
        for r in records
    )
    estimated_count = sum(
        r[5] == "MassSource::Estimated"
        for r in records
    )
    semi_count = sum(
        r[5] == "MassSource::SemiEmpirical"
        for r in records
    )
    if len(records) != EXPECTED_RECORDS:
        raise ValueError(
            f"Record count mismatch: expected "
            f"{EXPECTED_RECORDS}, got {len(records)}"
        )
    if estimated_count != EXPECTED_ESTIMATED:
        raise ValueError(
            f"Estimated count mismatch: expected "
            f"{EXPECTED_ESTIMATED}, got {estimated_count}"
        )
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="\n") as file:
        file.write(
            "// Generated from AME2026. Do not edit manually.\n"
        )
        file.write(
            "// Fields: Z, N, A, mass(u), uncertainty(u), "
            "source, hasMass, hasUncertainty.\n"
        )
        for record in records:
            z, n, a, mass, uncertainty, source, has_mass, has_uncertainty = record
            file.write(
                f"{{{z}, {n}, {a}, "
                f"{format_double(mass)}, "
                f"{format_double(uncertainty)}, "
                f"{source}, "
                f"{str(has_mass).lower()}, "
                f"{str(has_uncertainty).lower()}}},\n"
            )
    print(f"Total records: {len(records)}")
    print(f"Evaluated: {evaluated_count}")
    print(f"Estimated: {estimated_count}")
    print(f"Semi-empirical fallback required: {semi_count}")
    print(f"Output: {OUTPUT}")
if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)