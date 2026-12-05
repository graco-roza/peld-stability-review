"""Audit public Darwin Core archives. Usage: python3 research-development/audit-archives.py ARCHIVE_DIR."""
import hashlib
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd

OUT = Path("research-development/tables")
ARCHIVES = Path(sys.argv[1])
GROUP = {"phyto": "Phytoplankton", "zoo": "Zooplankton", "ichthyo": "Ichthyoplankton",
         "benthos": "Benthos", "fish": "Fish", "shrimp": "Pink shrimp",
         "dolphin": "Dolphins", "vegetation": "Submerged vegetation", "daily_water": "Porto Rei daily water"}

def table(z, filename):
    match = next((name for name in z.namelist() if Path(name).name == filename), None)
    if match is None:
        return pd.DataFrame()
    with z.open(match) as f:
        return pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")

def dates(col):
    # The archives mix ISO and US month/day/two-digit-year strings.
    slash = col.str.contains("/", regex=False)
    parsed = pd.to_datetime(col.where(~slash), format="%Y-%m-%d", errors="coerce")
    parsed = parsed.fillna(pd.to_datetime(col.where(slash), format="%m/%d/%y", errors="coerce"))
    return parsed.fillna(pd.to_datetime(col.where(slash), format="%m/%d/%Y", errors="coerce"))

def numeric(s):
    return pd.to_numeric(s.str.replace(",", ".", regex=False), errors="coerce")

def norm_unit(value, field):
    if field == "Water temperature":
        return "°C"
    if field in {"Ammonium", "Nitrite+Nitrate", "Phosphate", "Silicate"}:
        return "µmol/L"
    if field == "Chlorophyll a":
        return "µg/L"
    return value

def range_of_days(s):
    return dict(first_date=s.min(), last_date=s.max(), days=s.nunique(), months=s.dt.to_period("M").nunique())

def pipe(values):
    return " | ".join(sorted(set(x for x in values if isinstance(x, str) and x)))

def filled(d, field):
    return int(d[field].str.strip().ne("").sum()) if field in d else 0

def emit(rows, name):
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / f"{name}.csv", index=False)
    return frame

def fish_ids(ids):
    """Align the publisher's year:month keys while leaving taxon suffixes intact."""
    return ids.str.replace(r":((?:19|20)\d{2}):0?(\d{1,2})(?=:)",
                           lambda m: f":{m[1]}:{int(m[2]):02d}", regex=True)

def serial_id(ids):
    return pd.to_numeric(ids.str.extract(r":(\d+)$", expand=False), errors="coerce")

archive_rows, bio_rows, station_rows, water_rows, registry, quant_rows = [], [], [], [], [], []
archive_events, observed_bio, daily = {}, {}, {}
for key, label in GROUP.items():
    path = ARCHIVES / (key + ".zip")
    with ZipFile(path) as z:
        e = table(z, "event.txt")
        o = table(z, "occurrence.txt")
        m_name = next(n for n in z.namelist() if "measurement" in n.lower() and n.endswith(".txt"))
        m = table(z, Path(m_name).name)
    raw_occ_orphan = int((~o.id.isin(e.id)).sum()) if len(o) else 0
    if key == "fish":
        e["id"] = fish_ids(e.id)
        o["id"] = fish_ids(o.id)
        o["occurrenceID"] = fish_ids(o.occurrenceID)
        m["id"] = fish_ids(m.id)
        m["occurrenceID"] = fish_ids(m.occurrenceID)
    assert e.id.is_unique, key
    e["date"] = dates(e.eventDate)
    e["station"] = e.locality.str.strip()
    e["lat"] = numeric(e.get("decimalLatitude", pd.Series("", index=e.index)))
    e["lon"] = numeric(e.get("decimalLongitude", pd.Series("", index=e.index)))
    archive_events[key] = e
    o_ids = set(o.id) if len(o) else set()
    present_ids = set(o.id[o.occurrenceStatus.str.lower() == "present"]) if len(o) else set()
    b = e[e.id.isin(o_ids)]
    date_key = e.id.str.extract(r":((?:19|20)\d{2})[:-](\d{1,2})", expand=True)
    key_month = date_key[0] + "-" + date_key[1].str.zfill(2)
    comparable = key_month.notna() & e.date.notna()
    conflicts = comparable & key_month.ne(e.date.dt.strftime("%Y-%m"))
    e["calendar_key_conflict"] = conflicts
    observed_bio[key] = e[e.id.isin(o_ids) & ~conflicts][["date", "station", "lat", "lon"]].dropna(subset=["date"])
    count = m[m.measurementType.str.lower().str.replace(" ", "").eq("individualcount") |
              m.measurementType.str.lower().eq("biomass")].copy()
    if len(o) and len(count):
        count_key = "full occurrence ID"
        left = o[["id", "occurrenceID"]].rename(columns={"occurrenceID": "occ_key"})
        if "occurrenceID" in count and filled(count, "occurrenceID"):
            right = count.rename(columns={"occurrenceID": "occ_key"})
        else:
            count_key = "event ID + matching numeric occurrence/biotic suffix (candidate)"
            left["occ_key"] = serial_id(left.occ_key)
            right = count.assign(occ_key=serial_id(count.measurementID))
        keys = ["id", "occ_key"]
        left = left[left.occ_key.notna() & left.occ_key.ne("")]
        right = right[right.occ_key.notna() & right.occ_key.ne("")]
        left_unique = left[~left.duplicated(keys, keep=False)]
        right_unique = right[~right.duplicated(keys, keep=False)]
        exact = left_unique.merge(right_unique, on=keys, validate="one_to_one")
        quant_rows.append(dict(dataset=label, candidate_join_key=count_key, occurrence_rows=len(o), quantity_rows=len(count),
            unique_links=len(exact), finite_quantities=int(numeric(exact.measurementValue).notna().sum()),
            nonpositive_or_missing_effort_events=(int((numeric(e.sampleSizeValue).fillna(0) <= 0).sum())
                                                  if "sampleSizeValue" in e and key != "dolphin" else None)))
    archive_rows.append(dict(dataset=label, events=len(e), valid_event_dates=int(e.date.notna().sum()),
                             id_date_month_conflicts=int((comparable & key_month.ne(e.date.dt.strftime("%Y-%m"))).sum()),
                             stations=e.station.nunique(), start=e.date.min(), end=e.date.max(),
                             occurrence_rows=len(o), events_with_occurrence_rows=len(b),
                             events_with_positive_status=len(present_ids & set(e.id)),
                             events_without_occurrence=len(e)-len(b),
                             orphan_occurrence_rows_literal=raw_occ_orphan,
                             orphan_occurrence_rows_after_id_normalization=int((~o.id.isin(e.id)).sum()) if len(o) else 0,
                             explicit_absent_rows=int(o.occurrenceStatus.str.lower().eq("absent").sum()) if len(o) else 0,
                             organism_measurement_rows_with_occurrence_key=filled(m, "occurrenceID"),
                             sample_size_numeric=int(numeric(e.sampleSizeValue).notna().sum()) if "sampleSizeValue" in e else 0,
                             sample_size_populated=filled(e, "sampleSizeValue"),
                             sample_size_units=pipe(e.get("sampleSizeUnit", [])),
                             effort_populated=filled(e, "samplingEffort"), effort_field_examples=pipe(e.get("samplingEffort", []))))
    bio_rows.append(dict(dataset=label, **range_of_days(b.date), stations=b.station.nunique(),
                         locality=pipe(b.station), occurrence_types=pipe(o.get("occurrenceStatus", [])),
                         protocol=pipe(b.samplingProtocol)))
    registry.append(dict(dataset=label, source=path.with_suffix(".url").read_text().strip(),
                         archive_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    for station, d in e.groupby("station"):
        station_rows.append(dict(dataset=label, station=station, events=len(d),
                                 **range_of_days(d.date), latitude=d.lat.median() if d.lat.notna().any() else np.nan,
                                 longitude=d.lon.median() if d.lon.notna().any() else np.nan,
                                 events_with_occurrence=d.id.isin(o_ids).sum(),
                                 occurrence_first=d.loc[d.id.isin(o_ids), "date"].min(),
                                 occurrence_last=d.loc[d.id.isin(o_ids), "date"].max()))
    m["field"] = m.measurementType.replace({"Chlorophyl a": "Chlorophyll a"})
    m["value"] = numeric(m.measurementValue)
    e_cols = e[["id", "date", "station"]]
    m = m.merge(e_cols, on="id", how="left", validate="many_to_one", indicator=True)
    for field, part in m.groupby("field"):
        selected = part[part.value.notna() & part.date.notna()]
        expected = e[e.date.notna()]
        unmeasured = set(expected.id) - set(selected.id)
        values = selected.value
        water_rows.append(dict(dataset=label, variable=field, encoded_units=pipe(part.measurementUnit),
            units=pipe(norm_unit(x, field) for x in part.measurementUnit), measurement_rows=len(part),
            orphan_measurements=int(part._merge.eq("left_only").sum()),
            nonnumeric_or_blank=int(part.value.isna().sum()), finite_dated_events=selected.id.nunique(),
            event_dates_in_archive=len(expected), events_without_finite_value=len(unmeasured),
            finite_events_with_biology=selected[selected.id.isin(o_ids)].id.nunique(),
            stations=selected.station.nunique(), min=values.min(), max=values.max(),
            **range_of_days(selected.date)))
        if key == "daily_water":
            assert selected.date.is_unique
            full_index = pd.date_range(expected.date.min(), expected.date.max())
            daily[field] = selected.set_index("date").value.reindex(full_index)

emit(registry, "public-archive-provenance")
emit(archive_rows, "public-event-audit")
emit(bio_rows, "public-biological-occurrence-support")
emit(quant_rows, "public-quantity-join-audit")
emit(station_rows, "public-station-coverage")
env = emit(water_rows, "public-measurement-coverage")

def mapped_count(a, b, same_day, km=0.1):
    """Count date/location pairs within 100 m as a proximity screen."""
    if same_day:
        a = a.dropna(subset=["lat", "lon"]).copy()
        b = b.dropna(subset=["lat", "lon"]).copy()
        a["month"] = a.date
        b["month"] = b.date
    else:
        a = a.dropna(subset=["lat", "lon"]).copy()
        b = b.dropna(subset=["lat", "lon"]).copy()
        a["month"] = a.date.dt.to_period("M")
        b["month"] = b.date.dt.to_period("M")
    cols = ["month", "lat", "lon"]
    pairs = a[cols].drop_duplicates().merge(b[cols].drop_duplicates(), on="month")
    dy = (pairs.lat_x - pairs.lat_y) * 111.2
    dx = (pairs.lon_x - pairs.lon_y) * 111.2 * np.cos(np.radians((pairs.lat_x + pairs.lat_y) / 2))
    nearby = pairs[dx**2 + dy**2 <= km**2]
    return int(nearby.month.nunique()), len(nearby)

keys = [k for k in GROUP if k != "daily_water"]
pair_rows = []
for i, a in enumerate(keys):
    for b in keys[i + 1:]:
        left = observed_bio[a]
        right = observed_bio[b]
        shared_months = set(left.date.dt.to_period("M")) & set(right.date.dt.to_period("M"))
        shared_days = set(left.date) & set(right.date)
        nearby_months, _ = mapped_count(left, right, same_day=False)
        nearby_days, nearby_pairs = mapped_count(left, right, same_day=True)
        pair_rows.append(dict(group_1=GROUP[a], group_2=GROUP[b], shared_calendar_months=len(shared_months),
            shared_calendar_days=len(shared_days), months_with_stations_within_100m=nearby_months,
            days_with_stations_within_100m=nearby_days, co_located_coordinate_day_pairs=nearby_pairs,
            stations_without_coordinates_group_1=left.loc[left.lat.isna() | left.lon.isna(), "station"].nunique(),
            stations_without_coordinates_group_2=right.loc[right.lat.isna() | right.lon.isna(), "station"].nunique()))
emit(pair_rows, "public-overlap-location-screen")

daily_rows = []
month_support = {}
for field, v in daily.items():
    present = v.notna()
    runs = present.groupby(present.ne(present.shift()).cumsum()).sum()
    # Windows are sampling opportunities only and overlap one another.
    month_part = present.groupby(present.index.to_period("M")).agg(["sum", "count"])
    month_support[field] = month_part.index[month_part["sum"] >= 20]
    daily_rows.append(dict(variable=field, window_days=len(present), recorded_days=present.sum(),
        missing_days=(~present).sum(), max_valid_run_days=runs.max(), max_missing_run_days=(
            (~present).groupby(present.ne(present.shift()).cumsum()).sum().max()),
        complete_7day_windows=int((present.rolling(7).sum() == 7).sum()),
        complete_30day_windows=int((present.rolling(30).sum() == 30).sum()),
        months_with_20_or_more_days=len(month_support[field])))
emit(daily_rows, "porto-rei-daily-readiness")

cal = pd.read_csv(OUT / "biological-month-index.csv")
cal = cal[cal.period.eq("focal")].copy()
cal.month = pd.PeriodIndex(cal.month, freq="M")
daily_pairs = []
for group, d in cal.groupby("group"):
    pairs = dict(group=group, screened_months=len(d))
    for field, month_index in month_support.items():
        pairs[field.lower() + "_at_least_20_days_same_month"] = int(d.month.isin(month_index).sum())
    daily_pairs.append(pairs)
emit(daily_pairs, "porto-rei-biological-calendar-overlap")

support = []
for key, series in daily.items():
    for month, seen in series.notna().groupby(series.index.to_period("M")):
        support.append(dict(series=f"Porto Rei {key.lower()}", month=str(month), observed=int(seen.sum()), expected=len(seen)))
for (group, field), value in env.groupby(["dataset", "variable"]):
    if group == "Phytoplankton" and field in {"Seston", "Chlorophyll a", "Ammonium", "Secchi", "Nitrite+Nitrate", "Phosphate", "Silicate"}:
        assert len(value) == 1
        e = archive_events["phyto"]
        with ZipFile(ARCHIVES / "phyto.zip") as z:
            m = table(z, "measurementorfacts.txt")
        m = m[m.measurementType.replace({"Chlorophyl a": "Chlorophyll a"}) == field]
        ids = set(m.id[numeric(m.measurementValue).notna()])
        for month, samples in e.groupby(e.date.dt.to_period("M")):
            support.append(dict(series=field, month=str(month), observed=int(samples.id.isin(ids).sum()), expected=len(samples)))
emit(support, "physical-month-support")
