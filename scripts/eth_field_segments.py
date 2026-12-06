from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import TypeAlias

import laspy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.warp import transform
from scipy.spatial import cKDTree

from scripts.eth_change_dtm import CHUNK_POINTS, GROUND_CLASS

PROFILE_STEP = 0.25
CORRIDOR_M = 10.0


@dataclass(frozen=True)
class OsmWay:
    way_id: str
    tags: dict[str, str]
    coordinates: tuple[tuple[float, float], ...]


@dataclass(frozen=True)
class ProtectedArea:
    name: str
    rings: tuple[tuple[tuple[float, float], ...], ...]


@dataclass(frozen=True)
class Segment:
    segment_id: str
    way_id: str
    tags: dict[str, str]
    x0: float
    y0: float
    x1: float
    y1: float
    length: float
    lat: float
    lon: float
    in_protected_area: bool
    route_member: bool = False
    route_names: str = ""


@dataclass(frozen=True)
class PointSet:
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    classification: np.ndarray
    return_number: np.ndarray


@dataclass(frozen=True)
class Profile:
    depth_m: float
    width_m: float
    ground_points_per_m2: float
    status: str
    reason: str
    bin_centres: np.ndarray
    bins: np.ndarray
    shoulder: float
    adjusted_z: np.ndarray
    along: np.ndarray
    across: np.ndarray


@dataclass(frozen=True)
class LasBounds:
    path: Path
    xmin: float
    ymin: float
    xmax: float
    ymax: float


@dataclass(frozen=True)
class EpochIndex:
    points: PointSet
    tree: cKDTree
    origin_x: float
    origin_y: float

    def corridor(self, segment: Segment) -> PointSet:
        midpoint = [(segment.x0 + segment.x1) / 2, (segment.y0 + segment.y1) / 2]
        candidates = self.tree.query_ball_point(midpoint, segment.length / 2 + CORRIDOR_M)
        indices = np.asarray(candidates, dtype=np.int64)
        points = PointSet(self.points.x[indices], self.points.y[indices], self.points.z[indices], self.points.classification[indices], self.points.return_number[indices])
        dx, dy = segment.x1 - segment.x0, segment.y1 - segment.y0
        along = (points.x - segment.x0) * dx / segment.length + (points.y - segment.y0) * dy / segment.length
        across = -(points.x - segment.x0) * dy / segment.length + (points.y - segment.y0) * dx / segment.length
        keep = (along >= 0) & (along <= segment.length) & (np.abs(across) <= CORRIDOR_M)
        return PointSet(points.x[keep], points.y[keep], points.z[keep], points.classification[keep], points.return_number[keep])


JsonValue: TypeAlias = str | int | float | bool | None | list["JsonValue"] | dict[str, "JsonValue"]


def point_in_ring(x: float, y: float, ring: tuple[tuple[float, float], ...]) -> bool:
    inside = False
    previous = ring[-1]
    for current in ring:
        x1, y1 = previous
        x2, y2 = current
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            inside = not inside
        previous = current
    return inside


def point_in_area(x: float, y: float, area: ProtectedArea) -> bool:
    return any(point_in_ring(x, y, ring) for ring in area.rings if len(ring) >= 3)


def parse_osm(path: Path, highways: set[str]) -> tuple[list[OsmWay], list[ProtectedArea]]:
    data = json.loads(path.read_text())
    elements = data["elements"]
    ways: list[OsmWay] = []
    areas: list[ProtectedArea] = []
    route_members: dict[str, set[str]] = {}
    for element in elements:
        tags = element.get("tags", {})
        route = tags.get("route", "")
        if element["type"] != "relation" or not (tags.get("type") == "route" or route in {"hiking", "foot", "bicycle"}):
            continue
        for member in element.get("members", []):
            if member.get("type") == "way" and "ref" in member:
                route_members.setdefault(str(member["ref"]), set()).add(str(tags.get("name", "")))
    for element in elements:
        tags = {str(key): str(value) for key, value in element.get("tags", {}).items()}
        geometry = tuple((float(point["lon"]), float(point["lat"])) for point in element.get("geometry", []))
        if element["type"] == "way" and ((tags.get("highway") in highways) or tags.get("waterway") == "ditch"):
            way_id = str(element["id"])
            names = "; ".join(sorted(name for name in route_members.get(way_id, set()) if name))
            way_tags = dict(tags)
            way_tags["route_member"] = "true" if way_id in route_members else "false"
            way_tags["route_names"] = names
            ways.append(OsmWay(way_id, way_tags, geometry))
        if tags.get("boundary") != "protected_area":
            continue
        rings: list[tuple[tuple[float, float], ...]] = []
        if geometry:
            rings.append(geometry)
        for member in element.get("members", []):
            member_geometry = tuple((float(point["lon"]), float(point["lat"])) for point in member.get("geometry", []))
            if member_geometry:
                rings.append(member_geometry)
        if rings:
            areas.append(ProtectedArea(tags.get("name", ""), tuple(rings)))
    return ways, areas


def project_coordinates(coordinates: tuple[tuple[float, float], ...]) -> tuple[np.ndarray, np.ndarray]:
    lon = [point[0] for point in coordinates]
    lat = [point[1] for point in coordinates]
    x, y = transform("EPSG:4326", "EPSG:2180", lon, lat)
    return np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)


def split_way(way: OsmWay, areas: list[ProtectedArea], segment_length: float) -> list[Segment]:
    x, y = project_coordinates(way.coordinates)
    if x.size < 2:
        return []
    pieces: list[Segment] = []
    piece_number = 0
    for index in range(x.size - 1):
        dx, dy = float(x[index + 1] - x[index]), float(y[index + 1] - y[index])
        edge_length = math.hypot(dx, dy)
        if edge_length == 0:
            continue
        count = int(edge_length // segment_length)
        remainder = edge_length - count * segment_length
        lengths = [segment_length] * count
        if remainder >= segment_length / 2:
            lengths.append(remainder)
        position = 0.0
        for length in lengths:
            start_fraction = position / edge_length
            end_fraction = (position + length) / edge_length
            x0, y0 = float(x[index] + dx * start_fraction), float(y[index] + dy * start_fraction)
            x1, y1 = float(x[index] + dx * end_fraction), float(y[index] + dy * end_fraction)
            piece_number += 1
            mid_lon = float(way.coordinates[index][0] + (way.coordinates[index + 1][0] - way.coordinates[index][0]) * (position + length / 2) / edge_length)
            mid_lat = float(way.coordinates[index][1] + (way.coordinates[index + 1][1] - way.coordinates[index][1]) * (position + length / 2) / edge_length)
            areas_at_midpoint = [area for area in areas if point_in_area(mid_lon, mid_lat, area)]
            pieces.append(Segment(f"{way.way_id}_{piece_number:03d}", way.way_id, way.tags, x0, y0, x1, y1, length, mid_lat, mid_lon, bool(areas_at_midpoint), way.tags.get("route_member") == "true", way.tags.get("route_names", "")))
            position += length
    return pieces


def read_bounds(paths: list[Path]) -> list[LasBounds]:
    bounds = []
    for path in paths:
        with laspy.open(path) as reader:
            bounds.append(LasBounds(path, float(reader.header.mins[0]), float(reader.header.mins[1]), float(reader.header.maxs[0]), float(reader.header.maxs[1])))
    return bounds


def intersects_union(segment: Segment, bounds: list[LasBounds]) -> bool:
    xmin, xmax = sorted((segment.x0, segment.x1))
    ymin, ymax = sorted((segment.y0, segment.y1))
    if not bounds:
        return False
    return any(bound.xmax >= xmin and bound.xmin <= xmax and bound.ymax >= ymin and bound.ymin <= ymax for bound in bounds)


def read_epoch(paths: list[Path], bounds: list[LasBounds], segments: list[Segment], datum: float, epoch: str) -> EpochIndex:
    xmin = min(bound.xmin for bound in bounds)
    ymin = min(bound.ymin for bound in bounds)
    xmax = max(bound.xmax for bound in bounds)
    ymax = max(bound.ymax for bound in bounds)
    cols, rows = math.ceil(xmax - xmin) + 1, math.ceil(ymax - ymin) + 2
    affine = from_origin(xmin, ymax + 1, 1, 1)
    shapes = []
    for segment in segments:
        dx, dy = segment.x1 - segment.x0, segment.y1 - segment.y0
        ux, uy = dx / segment.length, dy / segment.length
        px, py = -uy * CORRIDOR_M, ux * CORRIDOR_M
        shapes.append(({"type": "Polygon", "coordinates": [[(segment.x0 + px, segment.y0 + py), (segment.x1 + px, segment.y1 + py), (segment.x1 - px, segment.y1 - py), (segment.x0 - px, segment.y0 - py), (segment.x0 + px, segment.y0 + py)]]}, 1))
    mask = rasterize(shapes, out_shape=(rows, cols), transform=affine, fill=0, dtype="uint8", all_touched=True).astype(bool)
    points_x: list[np.ndarray] = []
    points_y: list[np.ndarray] = []
    points_z: list[np.ndarray] = []
    classes: list[np.ndarray] = []
    returns: list[np.ndarray] = []
    for path in paths:
        with laspy.open(path) as reader:
            for chunk in reader.chunk_iterator(CHUNK_POINTS):
                x, y, z = np.asarray(chunk.x), np.asarray(chunk.y), np.asarray(chunk.z) + (datum if epoch == "early" else 0.0)
                cols_i = np.floor(x - xmin).astype(np.int64)
                rows_i = np.floor(ymax + 1 - y).astype(np.int64)
                inside = (cols_i >= 0) & (cols_i < cols) & (rows_i >= 0) & (rows_i < rows)
                keep = np.zeros(x.size, dtype=bool)
                keep[inside] = mask[rows_i[inside], cols_i[inside]]
                if keep.any():
                    points_x.append(x[keep])
                    points_y.append(y[keep])
                    points_z.append(z[keep])
                    classes.append(np.asarray(chunk.classification)[keep])
                    returns.append(np.asarray(chunk.return_number)[keep])
    empty = np.array([], dtype=np.float64)
    points = PointSet(np.concatenate(points_x) if points_x else empty, np.concatenate(points_y) if points_y else empty, np.concatenate(points_z) if points_z else empty, np.concatenate(classes) if classes else np.array([], dtype=np.uint8), np.concatenate(returns) if returns else np.array([], dtype=np.uint8))
    return EpochIndex(points, cKDTree(np.column_stack((points.x, points.y))), xmin, ymin)


def profile(points: PointSet, segment: Segment) -> Profile:
    dx, dy = segment.x1 - segment.x0, segment.y1 - segment.y0
    ux, uy = dx / segment.length, dy / segment.length
    along_all = (points.x - segment.x0) * ux + (points.y - segment.y0) * uy
    across_all = -(points.x - segment.x0) * uy + (points.y - segment.y0) * ux
    ground = points.classification == GROUND_CLASS
    selected = ground & (np.abs(across_all) <= 8)
    along, across, z = along_all[selected], across_all[selected], points.z[selected]
    centres = np.arange(-8 + PROFILE_STEP / 2, 8, PROFILE_STEP)
    bins = np.full(centres.shape, np.nan)
    counts = np.zeros(centres.shape, dtype=np.int64)
    if z.size < 3:
        return Profile(math.nan, math.nan, 0.0, "not_ok", "too_few_points", centres, bins, math.nan, z, along, across)
    design_mask = (np.abs(across) >= 3) & (np.abs(across) <= 8)
    if design_mask.sum() < 2:
        return Profile(math.nan, math.nan, 0.0, "not_ok", "no_shoulder", centres, bins, math.nan, z, along, across)
    design = np.column_stack((np.ones(int(design_mask.sum())), along[design_mask]))
    coef = np.linalg.lstsq(design, z[design_mask], rcond=None)[0]
    adjusted = z - (coef[0] + coef[1] * along)
    bin_index = np.floor((across + 8) / PROFILE_STEP).astype(np.int64)
    for index in range(centres.size):
        values = adjusted[bin_index == index]
        counts[index] = values.size
        if values.size >= 3:
            bins[index] = float(np.median(values))
    shoulder_mask = (np.abs(centres) >= 3) & (np.abs(centres) <= 8) & np.isfinite(bins)
    if not shoulder_mask.any():
        return Profile(math.nan, math.nan, 0.0, "not_ok", "no_shoulder", centres, bins, math.nan, adjusted, along, across)
    shoulder = float(np.median(bins[shoulder_mask]))
    shoulder_trend = np.polyfit(centres[shoulder_mask], bins[shoulder_mask], 1)
    bins = bins - (shoulder_trend[0] * centres + shoulder_trend[1]) + shoulder
    smoothed = np.full(bins.shape, np.nan)
    for index in range(1, bins.size - 1):
        window = bins[index - 1:index + 2]
        if np.isfinite(window).all():
            smoothed[index] = float(np.median(window))
    centre_mask = (np.abs(centres) <= 2.5) & np.isfinite(smoothed)
    if not centre_mask.any():
        return Profile(math.nan, math.nan, float(np.sum(ground & (np.abs(across_all) <= 2)) / (segment.length * 4)), "not_ok", "too_few_points", centres, bins, shoulder, adjusted, along, across)
    candidates = np.flatnonzero(centre_mask)
    minimum_index = int(candidates[np.argmin(smoothed[candidates])])
    depth = shoulder - float(smoothed[minimum_index])
    threshold = shoulder - depth / 2
    left = minimum_index
    right = minimum_index
    while left > 0 and np.isfinite(bins[left - 1]) and bins[left - 1] < threshold:
        left -= 1
    while right + 1 < bins.size and np.isfinite(bins[right + 1]) and bins[right + 1] < threshold:
        right += 1
    width = float((right - left + 1) * PROFILE_STEP)
    density = float(np.sum(ground & (np.abs(across_all) <= 2)) / (segment.length * 4))
    return Profile(depth, width, density, "ok", "", centres, bins, shoulder, adjusted, along, across)


def canopy(points: PointSet, segment: Segment) -> tuple[float, str]:
    dx, dy = segment.x1 - segment.x0, segment.y1 - segment.y0
    across = -(points.x - segment.x0) * dy / segment.length + (points.y - segment.y0) * dx / segment.length
    ground = points.classification == GROUND_CLASS
    first = (points.return_number == 1) & (np.abs(across) <= 5)
    local_ground = float(np.median(points.z[ground])) if ground.any() else math.nan
    if not first.any() or not math.isfinite(local_ground):
        return math.nan, "unknown"
    cover = float(np.mean(points.z[first] - local_ground > 2))
    category = "open" if cover < 0.2 else "partial" if cover <= 0.6 else "closed"
    return cover, category


def cell_difference(early: PointSet, late: PointSet, segment: Segment) -> float:
    def cells(points: PointSet) -> dict[tuple[int, int], float]:
        dx, dy = segment.x1 - segment.x0, segment.y1 - segment.y0
        along = (points.x - segment.x0) * dx / segment.length + (points.y - segment.y0) * dy / segment.length
        across = -(points.x - segment.x0) * dy / segment.length + (points.y - segment.y0) * dx / segment.length
        mask = (points.classification == GROUND_CLASS) & (np.abs(across) <= 2)
        keys = np.column_stack((np.floor(along[mask]).astype(np.int64), np.floor(across[mask]).astype(np.int64)))
        values = points.z[mask]
        result: dict[tuple[int, int], float] = {}
        if keys.size:
            for key in np.unique(keys, axis=0):
                selected = (keys[:, 0] == key[0]) & (keys[:, 1] == key[1])
                result[(int(key[0]), int(key[1]))] = float(np.median(values[selected]))
        return result
    first, second = cells(early), cells(late)
    shared = first.keys() & second.keys()
    return float(np.median([second[cell] - first[cell] for cell in shared])) if shared else math.nan


def plot_profile(path: Path, late: Profile, early: Profile) -> None:
    figure, axis = plt.subplots(figsize=(8, 4))
    axis.plot(late.bin_centres, late.bins, label="2025")
    axis.plot(early.bin_centres, early.bins, label="2018")
    axis.axhline(late.shoulder, color="black", linestyle="--", label="2025 shoulder")
    axis.axhline(late.shoulder - late.depth_m / 2, color="gray", linestyle=":", label="half depth")
    axis.set(xlabel="Across-track distance (m)", ylabel="Detrended ground elevation (m)")
    axis.legend()
    figure.tight_layout()
    figure.savefig(path, dpi=140)
    plt.close(figure)


def properties(segment: Segment, early: Profile, late: Profile, cover: float, cover_class: str, diff: float, area_name: str) -> dict[str, JsonValue]:
    tags = segment.tags
    centre_lat, centre_lon = round(segment.lat, 6), round(segment.lon, 6)
    result: dict[str, JsonValue] = {
        "segment_id": segment.segment_id, "osm_way_id": segment.way_id,
        "highway": tags.get("highway", ""), "name": tags.get("name", ""),
        "protected_area_name": area_name,
        "route_member": segment.route_member,
        "route_names": segment.route_names,
        "surface": tags.get("surface", tags.get("tracktype", "")),
        "in_protected_area": segment.in_protected_area, "lat": centre_lat, "lon": centre_lon,
        "google_maps": f"https://www.google.com/maps/search/?api=1&query={centre_lat},{centre_lon}", "length_m": segment.length,
        "depth_2018_m": early.depth_m, "width_2018_m": early.width_m, "ground_points_per_m2_2018": early.ground_points_per_m2, "status_2018": early.status, "reason_2018": early.reason,
        "depth_2025_m": late.depth_m, "width_2025_m": late.width_m, "ground_points_per_m2_2025": late.ground_points_per_m2, "status_2025": late.status, "reason_2025": late.reason,
        "profile_bins_2018": int(np.isfinite(early.bins).sum()), "profile_bins_2025": int(np.isfinite(late.bins).sum()),
        "canopy_cover": cover, "canopy_class": cover_class, "depth_change_m": late.depth_m - early.depth_m,
        "median_cell_diff_m": diff,
    }
    for key, value in result.items():
        if isinstance(value, float) and not math.isfinite(value):
            result[key] = None
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--osm", type=Path, required=True)
    parser.add_argument("--highway", default="track,path,footway,cycleway,bridleway,unclassified")
    parser.add_argument("--late-laz", type=Path, nargs="+", required=True)
    parser.add_argument("--early-laz", type=Path, nargs="+", required=True)
    parser.add_argument("--datum-difference", type=float, default=0.1773)
    parser.add_argument("--segment-length", type=float, default=50.0)
    parser.add_argument("--out", type=Path, default=Path("data/results/kabacki/segments"))
    args = parser.parse_args()
    if args.segment_length <= 0:
        parser.error("--segment-length must be positive")
    highways = {value.strip() for value in args.highway.split(",") if value.strip()}
    ways, areas = parse_osm(args.osm, highways)
    late_bounds, early_bounds = read_bounds(args.late_laz), read_bounds(args.early_laz)
    bounds = late_bounds + early_bounds
    segments = [piece for way in ways for piece in split_way(way, areas, args.segment_length) if intersects_union(piece, bounds)]
    if not segments:
        raise SystemExit("No OSM segments matched the selected highway filter and LAZ coverage")
    early_index = read_epoch(args.early_laz, early_bounds, segments, args.datum_difference, "early")
    late_index = read_epoch(args.late_laz, late_bounds, segments, 0.0, "late")
    args.out.mkdir(parents=True, exist_ok=True)
    profile_dir = args.out / "profiles"
    profile_dir.mkdir(exist_ok=True)
    rows: list[dict[str, JsonValue]] = []
    features: list[dict[str, JsonValue]] = []
    for segment in segments:
        early_points = early_index.corridor(segment)
        late_points = late_index.corridor(segment)
        early_profile, late_profile = profile(early_points, segment), profile(late_points, segment)
        cover, cover_class = canopy(late_points, segment)
        area_name = next((area.name for area in areas if point_in_area(segment.lon, segment.lat, area)), "")
        row = properties(segment, early_profile, late_profile, cover, cover_class, cell_difference(early_points, late_points, segment), area_name)
        rows.append(row)
        lon, lat = transform("EPSG:2180", "EPSG:4326", [segment.x0, segment.x1], [segment.y0, segment.y1])
        features.append({"type": "Feature", "geometry": {"type": "LineString", "coordinates": [[lon[0], lat[0]], [lon[1], lat[1]]]}, "properties": row})
        if late_profile.status == "ok":
            plot_profile(profile_dir / f"{segment.segment_id}.png", late_profile, early_profile)
    fields = list(rows[0])
    with (args.out / "segments.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    (args.out / "segments.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": features}, allow_nan=False))
    canopy_counts: dict[str, int] = {}
    highway_counts: dict[str, int] = {}
    reasons: dict[str, int] = {}
    for row in rows:
        category = str(row["canopy_class"])
        road = str(row["highway"])
        canopy_counts[category] = canopy_counts.get(category, 0) + 1
        highway_counts[road] = highway_counts.get(road, 0) + 1
        for epoch in ("2018", "2025"):
            reason = str(row[f"reason_{epoch}"])
            if reason:
                reasons[reason] = reasons.get(reason, 0) + 1
    (args.out / "summary.json").write_text(json.dumps({"canopy_class": canopy_counts, "highway": highway_counts, "pieces_not_ok_by_reason": reasons}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
