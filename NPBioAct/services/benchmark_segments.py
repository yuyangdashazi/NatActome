"""Quy tắc phân đoạn chuẩn cho Bioactivity Benchmark Dataset.

Đây là nguồn chân lý duy nhất (single source of truth) cho 6 khoảng giá trị của
trang Download. Cả phần mô tả hiển thị trên trang lẫn truy vấn xuất TSV đều lấy
từ module này để tránh lệch ngưỡng giữa giao diện và dữ liệu tải về.

Quy tắc (u = Unit, v = Value, r = Relation):

    gt_ge     = r in {">", ">="}
    not_gt_ge = r not in {">", ">="}   (bao gồm cả r NULL/rỗng)

    đoạn 1: u == "μM" và (v <= 10)  và not_gt_ge            # v < 10 cũng bắt buộc not_gt_ge
    đoạn 2: u == "μM" và ((10 < v < 20) hoặc (v == 10 và gt_ge) hoặc (v == 20 và not_gt_ge))
    đoạn 3: u == "μM" và ((20 < v < 50) hoặc (v == 20 và gt_ge) hoặc (v == 50 và not_gt_ge))
    đoạn 4: u == "μM" và (v > 50 hoặc (v == 50 và gt_ge))
    đoạn 5: u == "%"  và (v > 50 hoặc (v == 50 và gt_ge))
    đoạn 6: u == "%"  và (v <= 50) và not_gt_ge             # v < 50 cũng bắt buộc not_gt_ge

Hệ quả của quy tắc: giá trị nằm đúng trên biên (10, 20, 50) được xếp vào đoạn
thấp hơn khi quan hệ KHÔNG phải ">"/">=", và xếp vào đoạn cao hơn khi quan hệ là
">"/">=".
"""

from dataclasses import dataclass
from typing import Callable, Dict, Tuple

from django.db.models import Count, Q


# --- Ranh giới giá trị (tính theo đơn vị của Activity_Unit) -----------------
LOW_BOUNDARY: float = 10.0
MIDDLE_BOUNDARY: float = 20.0
HIGH_BOUNDARY: float = 50.0

# Quan hệ biểu thị "lớn hơn" hoặc "lớn hơn hoặc bằng" — đây là các quan hệ quyết
# định giá trị nằm đúng trên biên sẽ thuộc về đoạn cao hơn.
GT_GE_RELATIONS: Tuple[str, ...] = (">", ">=")

# Các biến thể đơn vị nồng độ micromolar (chấp nhận cả micro sign U+00B5 và
# ký tự thay thế "uM" để chống lỗi mã hoá dữ liệu).
MU_UNITS: Tuple[str, ...] = ("μM", "µM", "uM")
PERCENT_UNITS: Tuple[str, ...] = ("%",)


# --- Danh mục loại hoạt tính hiển thị trên trang Download --------------------
PAGE_BIOACTIVITIES: Tuple[str, ...] = (
    "Cytotoxicity",
    "Antibacterial Activity",
    "Antifungal Activity",
    "Antitumor Activity",
    "Antiinflammatory Activity",
    "Antiproliferative Activity",
    "Antiviral Activity",
    "Agonist Activity",
    "Antioxidant Activity",
    "Antimalarial Activity",
)

# Các loại hoạt tính vẫn được phép tải (nhưng không hiển thị bộ lọc trên trang).
# "Antibiotic Activity" là tên cũ trong DB, chỉ giữ để URL/bookmark cũ vẫn hoạt động.
HIDDEN_BIOACTIVITIES: Tuple[str, ...] = (
    "Antagonist Activity",
    "Antimicrobial Activity",
    "Antiplasmodial Activity",
    "Antibiotic Activity",
)

ALLOWED_BIOACTIVITIES: Tuple[str, ...] = PAGE_BIOACTIVITIES + HIDDEN_BIOACTIVITIES

# DB đã đổi "Antibiotic Activity" thành "Antibacterial Activity". Chấp nhận cả hai
# tên đầu vào và khớp cả hai giá trị trong DB để URL/bookmark cũ vẫn dùng được.
BIOACTIVITY_ALIASES: Dict[str, Tuple[str, ...]] = {
    "Antibacterial Activity": ("Antibacterial Activity", "Antibiotic Activity"),
    "Antibiotic Activity": ("Antibacterial Activity", "Antibiotic Activity"),
}


def bioactivity_name_variants(bioactivity: str) -> Tuple[str, ...]:
    """Trả về các giá trị ``Bioactivity`` trong DB cần khớp cho một tên đầu vào."""
    return BIOACTIVITY_ALIASES.get(bioactivity, (bioactivity,))


def canonical_bioactivity_name(bioactivity: str) -> str:
    """Chuẩn hoá tên alias về tên chính thức hiện hành trong DB."""
    for canonical, variants in BIOACTIVITY_ALIASES.items():
        if bioactivity == canonical or bioactivity in variants:
            return canonical
    return bioactivity


class InvalidBenchmarkSelection(Exception):
    """Lựa chọn loại hoạt tính hoặc phân đoạn không hợp lệ."""


def gt_ge_relation() -> Q:
    """Điều kiện Relation thuộc nhóm ">" hoặc ">="."""
    return Q(Relation__in=GT_GE_RELATIONS)


def not_gt_ge_relation() -> Q:
    """Điều kiện Relation KHÔNG thuộc nhóm ">" / ">=".

    Bao gồm cả trường hợp Relation là NULL/rỗng.
    """
    return Q(Relation__isnull=True) | ~Q(Relation__in=GT_GE_RELATIONS)


def _segment_1_condition() -> Q:
    """Đoạn 1: μM, v <= 10, quan hệ không phải >/>=."""
    return (
        Q(Unit__in=MU_UNITS)
        & Q(Value__lte=LOW_BOUNDARY)
        & not_gt_ge_relation()
    )


def _segment_2_condition() -> Q:
    """Đoạn 2: μM, (10 < v < 20) hoặc (v = 10 & >/>=) hoặc (v = 20 & not >/>=)."""
    return (
        Q(Unit__in=MU_UNITS)
        & (
            (Q(Value__gt=LOW_BOUNDARY) & Q(Value__lt=MIDDLE_BOUNDARY))
            | (Q(Value=LOW_BOUNDARY) & gt_ge_relation())
            | (Q(Value=MIDDLE_BOUNDARY) & not_gt_ge_relation())
        )
    )


def _segment_3_condition() -> Q:
    """Đoạn 3: μM, (20 < v < 50) hoặc (v = 20 & >/>=) hoặc (v = 50 & not >/>=)."""
    return (
        Q(Unit__in=MU_UNITS)
        & (
            (Q(Value__gt=MIDDLE_BOUNDARY) & Q(Value__lt=HIGH_BOUNDARY))
            | (Q(Value=MIDDLE_BOUNDARY) & gt_ge_relation())
            | (Q(Value=HIGH_BOUNDARY) & not_gt_ge_relation())
        )
    )


def _segment_4_condition() -> Q:
    """Đoạn 4: μM, (v > 50) hoặc (v = 50 & >/>=)."""
    return Q(Unit__in=MU_UNITS) & (
        Q(Value__gt=HIGH_BOUNDARY)
        | (Q(Value=HIGH_BOUNDARY) & gt_ge_relation())
    )


def _segment_5_condition() -> Q:
    """Đoạn 5: %, (v > 50) hoặc (v = 50 & >/>=)."""
    return Q(Unit__in=PERCENT_UNITS) & (
        Q(Value__gt=HIGH_BOUNDARY)
        | (Q(Value=HIGH_BOUNDARY) & gt_ge_relation())
    )


def _segment_6_condition() -> Q:
    """Đoạn 6: %, v <= 50, quan hệ không phải >/>=."""
    return (
        Q(Unit__in=PERCENT_UNITS)
        & Q(Value__lte=HIGH_BOUNDARY)
        & not_gt_ge_relation()
    )


@dataclass(frozen=True)
class BenchmarkSegment:
    """Một phân đoạn của Bioactivity Benchmark Dataset."""

    identifier: str
    label: str
    description: str
    condition_factory: Callable[[], Q]

    def condition(self) -> Q:
        """Sinh điều kiện Q cho phân đoạn này."""
        return self.condition_factory()

    def as_metadata(self) -> Dict[str, str]:
        """Metadata để render trên trang Download."""
        return {
            "id": self.identifier,
            "label": self.label,
            "description": self.description,
        }


BENCHMARK_SEGMENTS: Tuple[BenchmarkSegment, ...] = (
    BenchmarkSegment(
        identifier="1",
        label="≤ 10 μM",
        description="Value ≤ 10 μM",
        condition_factory=_segment_1_condition,
    ),
    BenchmarkSegment(
        identifier="2",
        label="10 < v ≤ 20 μM",
        description="10 μM < Value ≤ 20 μM",
        condition_factory=_segment_2_condition,
    ),
    BenchmarkSegment(
        identifier="3",
        label="20 < v ≤ 50 μM",
        description="20 μM < Value ≤ 50 μM",
        condition_factory=_segment_3_condition,
    ),
    BenchmarkSegment(
        identifier="4",
        label="> 50 μM",
        description="Value > 50 μM",
        condition_factory=_segment_4_condition,
    ),
    BenchmarkSegment(
        identifier="5",
        label="> 50 %",
        description="Value > 50 %",
        condition_factory=_segment_5_condition,
    ),
    BenchmarkSegment(
        identifier="6",
        label="≤ 50 %",
        description="Value ≤ 50 %",
        condition_factory=_segment_6_condition,
    ),
)

SEGMENTS_BY_ID: Dict[str, BenchmarkSegment] = {
    segment.identifier: segment for segment in BENCHMARK_SEGMENTS
}


def segment_metadata():
    """Trả về metadata của 6 phân đoạn cho trang Download."""
    return [segment.as_metadata() for segment in BENCHMARK_SEGMENTS]


def get_segment(segment_id) -> BenchmarkSegment:
    """Lấy phân đoạn theo id; ném InvalidBenchmarkSelection nếu không hợp lệ."""
    try:
        return SEGMENTS_BY_ID[str(segment_id)]
    except KeyError:
        raise InvalidBenchmarkSelection("Invalid segment")


def bioactivity_condition(bioactivity: str) -> Q:
    """Điều kiện Q cho một loại hoạt tính (đã xử lý alias)."""
    if bioactivity not in ALLOWED_BIOACTIVITIES:
        raise InvalidBenchmarkSelection("Invalid bioactivity type")

    variants = bioactivity_name_variants(bioactivity)
    if len(variants) == 1:
        return Q(Bioactivity=variants[0])
    return Q(Bioactivity__in=variants)


def build_benchmark_query(bioactivity: str, segment_id) -> Q:
    """Ghép điều kiện lọc theo loại hoạt tính và phân đoạn giá trị."""
    segment = get_segment(segment_id)
    return bioactivity_condition(bioactivity) & segment.condition()


def _interval_bounds_present() -> Q:
    """Cả hai biên ``Lower`` và ``Upper`` phải có giá trị.

    Tương ứng ``if pd.isna(lower) or pd.isna(upper): return "Uncertain"`` trong
    quy tắc gốc — thiếu một biên thì khoảng không xác định nên KHÔNG tính là
    bioactive (kể cả khi biên còn lại đã đủ để kết luận).
    """
    return Q(Lower__isnull=False) & Q(Upper__isnull=False)


def _interval_molar_bioactive_condition() -> Q:
    """Dòng Positive cho đơn vị nồng độ: toàn bộ khoảng ≤ 10 μM.

    ``Upper`` là cận trên của khoảng giá trị đo được. Nếu ``Upper`` là biên mở
    thì giá trị thực vẫn nhỏ hơn ``Upper`` nên điều kiện ``Upper ≤ 10`` bao trùm
    cả hai trường hợp đóng/mở của biên trên.
    """
    return (
        Q(Unit__in=MU_UNITS)
        & _interval_bounds_present()
        & Q(Upper__lte=LOW_BOUNDARY)
    )


def _interval_percent_bioactive_condition() -> Q:
    """Dòng Positive cho đơn vị phần trăm: toàn bộ khoảng > 50 %.

    ``Lower_open = 1`` nghĩa là biên dưới mở, nên ``Lower = 50`` khi đó tương
    đương với "giá trị > 50 %" và vẫn được coi là Positive; ``Lower = 50`` với
    biên dưới đóng (bao gồm đúng 50) thì không.
    """
    return (
        Q(Unit__in=PERCENT_UNITS)
        & _interval_bounds_present()
        & (
            Q(Lower__gt=HIGH_BOUNDARY)
            | (Q(Lower=HIGH_BOUNDARY) & Q(Lower_open=1))
        )
    )


def _annotation_bioactive_condition() -> Q:
    """Dòng có ActivityIds bắt đầu bằng "Bio" (annotation lấy từ DB gốc)."""
    return Q(ActivityIds__startswith="Bio")


def bioactive_condition() -> Q:
    """Điều kiện 'Bioactive' (UNION) dùng cho biểu đồ Top 10 Bioactivities.

    Bảng benchmark mới lưu khoảng giá trị ``[Lower, Upper]`` cho từng endpoint
    (thay vì so sánh trực tiếp ``Value``/``Relation``). Một dòng được coi là
    "Positive" (bioactive) khi:

        - Unit là μM và ``Upper ≤ 10``  → toàn bộ khoảng nằm trong ≤ 10 μM;
        - Unit là %  và (``Lower > 50`` hoặc ``Lower = 50`` với ``Lower_open = 1``)
          → toàn bộ khoảng nằm trên 50 %.

    Ngoài ra dòng có ``ActivityIds`` bắt đầu bằng "Bio" cũng được tính là
    bioactive. Mọi trường hợp còn lại (khoảng nằm trên/dưới ngưỡng, đơn vị khác,
    hoặc ``Lower``/``Upper`` rỗng) được coi là "Uncertain" nên không được tính.

    Mức NP: một natural product thuộc một loại hoạt tính là bioactive khi có ÍT
    NHẤT MỘT target (một dòng) của loại hoạt tính đó thoả điều kiện trên; việc
    đếm NP_Id duy nhất được xử lý ở ``bioactive_np_ids`` và ``bioactivity_leaderboard``.
    """
    return (
        _interval_molar_bioactive_condition()
        | _interval_percent_bioactive_condition()
        | _annotation_bioactive_condition()
    )


def bioactive_np_ids(bioactivity: str):
    """Trả về danh sách NP_Id (duy nhất) thuộc tập 'Bioactive' của một loại hoạt tính."""
    from NPBioAct.models import NpsActivityBenchbark

    qs = (
        NpsActivityBenchbark.objects
        .filter(bioactivity_condition(bioactivity))
        .filter(bioactive_condition())
        .exclude(NP_Id__isnull=True)
        .values_list("NP_Id", flat=True)
        .distinct()
    )
    return list(qs)


def bioactivity_leaderboard():
    """Số liệu cho biểu đồ "Top 10 Bioactivities" trên trang Statistics.

    Trả về danh sách dict ``{"Bioactivity", "total_count", "active_count"}`` đã
    sắp xếp theo ``total_count`` giảm dần, trong đó:
        - ``total_count``: số Natural Products (NP_Id duy nhất) có hoạt tính này
          trong bảng tóm tắt ``nps_bioactivity_num`` (khớp bộ lọc ``?bioactivity=``);
        - ``active_count``: số Natural Products trong bảng benchmark thỏa
          ``bioactive_condition()`` (khoảng giá trị ≤ 10 μM, hoặc > 50 %, hoặc
          ActivityIds bắt đầu bằng 'Bio'), khớp bộ lọc ``?bioactive_bioactivity=``.

    Cả hai đều đếm NP_Id duy nhất nên không bị trùng theo từng target.
    """
    from NPBioAct.models import NpsActivityBenchbark, NpsBioactivityNum

    # Tổng (dự phòng) và số bioactive theo từng loại hoạt tính (một lượt quét benchmark).
    # Benchmark chỉ chứa các loại hoạt tính chính (PAGE_BIOACTIVITIES), nên tập này
    # cũng chính là phạm vi hiển thị của biểu đồ "Top 10 Bioactivities".
    bench_totals = {}
    actives = {}
    for row in (
        NpsActivityBenchbark.objects
        .exclude(Bioactivity__isnull=True)
        .exclude(Bioactivity="")
        .values("Bioactivity")
        .annotate(
            total_count=Count("NP_Id", distinct=True),
            active_count=Count("NP_Id", distinct=True, filter=bioactive_condition()),
        )
    ):
        bio = canonical_bioactivity_name(row["Bioactivity"])
        bench_totals[bio] = bench_totals.get(bio, 0) + row["total_count"]
        actives[bio] = actives.get(bio, 0) + row["active_count"]

    # Tổng số Natural Products (khớp bộ lọc ?bioactivity=), chỉ giữ các hoạt tính chính.
    totals = {}
    for row in (
        NpsBioactivityNum.objects
        .exclude(Bioactivity__isnull=True)
        .exclude(Bioactivity="")
        .values("Bioactivity")
        .annotate(total_count=Count("NP_Id", distinct=True))
    ):
        bio = canonical_bioactivity_name(row["Bioactivity"])
        if bio in bench_totals:
            totals[bio] = totals.get(bio, 0) + row["total_count"]

    leaderboard = [
        {
            "Bioactivity": bioactivity,
            "total_count": totals.get(bioactivity) or bench_totals.get(bioactivity, 0),
            "active_count": actives.get(bioactivity, 0),
        }
        for bioactivity in bench_totals
    ]
    leaderboard.sort(key=lambda item: item["total_count"], reverse=True)
    return leaderboard


def format_byte_size(num_bytes) -> str:
    """Đổi số byte sang chuỗi kích thước dễ đọc (B / KB / MB / GB)."""
    if not num_bytes:
        return "-"
    size = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1024 or unit == "GB":
            if unit == "B":
                return f"{int(size)} B"
            return f"{size:.2f} {unit}"
        size /= 1024
    return "-"


def benchmark_file_sizes():
    """Ước lượng kích thước TSV (byte) cho từng cặp (Bioactivity, segment).

    Kích thước được tính từ độ dài byte thực tế của các dòng khớp điều kiện của
    từng phân đoạn (cộng phần phân tách TAB + xuống dòng) nên trang Download phản
    ánh dữ liệu hiện tại của bảng thay vì một bảng kích thước tĩnh đã cũ.

    Trả về dict dạng {"<Bioactivity>": {"<segment id>": "<kích thước>"}}.
    """
    from django.db.models import BigIntegerField, Case, Sum, When
    from django.db.models.functions import Length

    from NPBioAct.models import NpsActivityBenchbark

    # Kích thước xấp xỉ của một dòng TSV: tổng độ dài byte 8 cột + 7 TAB + 1 xuống dòng.
    row_bytes = (
        Length("NP_Id")
        + Length("Bioactivity")
        + Length("Target_Id")
        + Length("Activity_Type")
        + Length("Unit")
        + Length("Relation")
        + Length("Value")
        + Length("ActivityIds")
        + 8
    )

    annotations = {
        f"size_{segment.identifier}": Sum(
            Case(
                When(segment.condition(), then=row_bytes),
                default=0,
                output_field=BigIntegerField(),
            )
        )
        for segment in BENCHMARK_SEGMENTS
    }

    rows = (
        NpsActivityBenchbark.objects
        .values("Bioactivity")
        .annotate(**annotations)
    )

    sizes: Dict[str, Dict[str, str]] = {}
    for row in rows:
        bioactivity = row.get("Bioactivity")
        if not bioactivity:
            continue
        sizes[bioactivity] = {
            segment.identifier: format_byte_size(row.get(f"size_{segment.identifier}"))
            for segment in BENCHMARK_SEGMENTS
        }
    return sizes
