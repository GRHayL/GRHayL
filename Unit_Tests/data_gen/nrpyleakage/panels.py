"""Native count followed by case-major doubles, one file per endpoint."""
from struct import Struct

COUNT = Struct("@i")
ENDPOINTS = ("unperturbed", "perturbed")


def write_pairs(directory, family, width, rows):
    layout = Struct(f"@{width}d")
    records = [tuple(layout.pack(*endpoint) for endpoint in pair) for pair in rows]
    if not records or any(len(pair) != 2 for pair in records):
        raise ValueError(f"Missing endpoint in {family}")
    for index, suffix in enumerate(ENDPOINTS):
        with (directory / f"{family}_{suffix}.bin").open("xb") as out:
            out.write(COUNT.pack(len(records)))
            out.writelines(pair[index] for pair in records)


def read_rows(path, width):
    data = path.read_bytes()
    layout = Struct(f"@{width}d")
    count, = COUNT.unpack_from(data)
    if count <= 0 or len(data) != COUNT.size + count * layout.size:
        raise ValueError(f"Invalid count or payload size in {path}")
    return list(layout.iter_unpack(data[COUNT.size:]))
