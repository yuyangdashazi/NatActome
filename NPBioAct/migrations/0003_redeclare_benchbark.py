"""Khai báo lại NpsActivityBenchbark thành model chỉ-đọc (unmanaged).

Bảng ``nps_activity_benchbark`` được tạo và quản lý bởi pipeline dữ liệu bên
ngoài, nên model được khai báo ``managed = False``. Migration này chỉ đồng bộ
trạng thái (state) của Django và KHÔNG thao tác trên database
(``database_operations`` rỗng) để tuyệt đối không làm thay đổi bảng thật.
"""

from django.db import migrations


class Migration(migrations.Migration):

    dependencies = [
        ("NPBioAct", "0002_dta_dti_prediction_tasks"),
    ]

    operations = [
        migrations.SeparateDatabaseAndState(
            database_operations=[],
            state_operations=[
                migrations.AlterModelOptions(
                    name="npsactivitybenchbark",
                    options={"managed": False},
                ),
            ],
        ),
    ]
