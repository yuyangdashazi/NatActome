from django.db import models

# Create your models here.

class NpsActivityData(models.Model):
    ActivityId = models.CharField(primary_key=True,max_length=20,verbose_name='Activity ID',)
    Collect_Database = models.CharField(max_length=20,blank=True,null=True,verbose_name='collect database')
    Collect_Database_Id = models.CharField(max_length=20,blank=True,null=True,verbose_name='collect database ID')
    NT_Id = models.CharField(max_length=20,verbose_name='NT ID',db_index=True)
    Reference = models.TextField(blank=True,null=True,verbose_name='reference')
    Reference_Type = models.CharField(max_length=20,blank=True,null=True,verbose_name='reference type')
    Assay_Description = models.TextField(blank=True,null=True,verbose_name='Assay Description')
    Activity_Type = models.CharField(max_length=100,blank=True,null=True,verbose_name='Activity Type')
    Activity_Relation = models.CharField(max_length=10,blank=True,null=True,verbose_name='Activity Relation')
    p_Value = models.CharField(max_length=20,blank=True,null=True,verbose_name='-lg (p-Value)')
    Activity_Value = models.FloatField(blank=True,null=True,verbose_name='Activity Value')
    Activity_Unit = models.CharField(max_length=100,blank=True,null=True,verbose_name='Activity Unit')
    Activity_Value_original = models.FloatField(blank=True, null=True, verbose_name='Activity Value original')
    Activity_Unit_original = models.CharField(max_length=100, blank=True, null=True, verbose_name='Activity Unit original')
    Bioactivity = models.CharField(max_length=255, blank=True, null=True, verbose_name='bioactivity')

    class Meta:
        db_table = 'nps_activity_data'  # 显式指定数据库表名

    def __str__(self):
        return self.activity_id

class NpsActivityBenchbark(models.Model):
    """Bioactivity Benchmark Dataset (ánh xạ bảng nps_activity_benchbark).

    Bảng do pipeline bên ngoài tạo và quản lý (managed=False): mỗi dòng là một
    endpoint hoạt tính của cặp NP–target (một NP_Id, một Target_Id, một loại
    hoạt tính cùng đơn vị, quan hệ và giá trị). Trường ``ActivityIds`` chứa (các)
    ActivityId nguồn, phân tách bằng dấu ``|`` và là duy nhất trên toàn bảng nên
    được dùng làm khóa chính chỉ-đọc để sắp xếp ổn định khi tải dữ liệu.

    Lưu ý: cột ``Value`` thực tế là varchar(80) trong MySQL nhưng mọi giá trị đều
    là số; model ánh xạ nó thành ``FloatField`` để các phép so sánh ngưỡng chạy
    theo số (thay vì so sánh chuỗi). Vì ``managed=False`` nên việc này không tạo
    hay thay đổi cấu trúc bảng; ``.values()`` vẫn trả về nguyên chuỗi đã lưu.

    Bảng mới bổ sung khoảng giá trị đã chuẩn hoá ``Lower``/``Upper`` (kèm cờ
    ``Lower_open`` cho biên dưới mở). Đây là nguồn cho quy tắc "Bioactive
    Natural Products" của biểu đồ Top 10 Bioactivities trên trang Statistics.
    """
    NP_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='NP ID', db_index=True)
    Bioactivity = models.CharField(max_length=255, blank=True, null=True, verbose_name='bioactivity')
    Target_Id = models.CharField(max_length=255, blank=True, null=True, verbose_name='Target ID', db_index=True)
    Activity_Type = models.CharField(max_length=255, blank=True, null=True, verbose_name='Activity Type')
    Unit = models.CharField(max_length=100, blank=True, null=True, verbose_name='Activity Unit')
    Relation = models.CharField(max_length=100, blank=True, null=True, verbose_name='Activity Relation')
    Value = models.FloatField(blank=True, null=True, verbose_name='Activity Value')
    Lower = models.FloatField(blank=True, null=True, verbose_name='Lower bound')
    Upper = models.FloatField(blank=True, null=True, verbose_name='Upper bound')
    # 1 = biên dưới mở (giá trị > Lower), 0 = biên dưới đóng (giá trị >= Lower).
    Lower_open = models.IntegerField(blank=True, null=True, verbose_name='Lower bound open')
    ActivityIds = models.CharField(max_length=255, primary_key=True, verbose_name='Activity Ids')

    class Meta:
        managed = False
        db_table = 'nps_activity_benchbark'  # 显式指定数据库表名

    def __str__(self):
        return str(self.ActivityIds)


class QualitativeBioactivityDataset(models.Model):
    """Standardized qualitative bioactivity annotations from original source databases."""
    ActivityId = models.CharField(max_length=20, primary_key=True, verbose_name='Activity ID')
    Collect_Database = models.CharField(max_length=255, blank=True, null=True, verbose_name='collect database')
    Collect_Database_Id = models.CharField(max_length=255, blank=True, null=True, verbose_name='collect database ID')
    NP_Id = models.CharField(max_length=100, blank=True, null=True, verbose_name='NP ID')
    Reference = models.TextField(blank=True, null=True, verbose_name='reference')
    Reference_Type = models.CharField(max_length=80, blank=True, null=True, verbose_name='reference type')
    Bioactivity = models.CharField(max_length=255, blank=True, null=True, verbose_name='bioactivity')

    class Meta:
        managed = False
        db_table = 'qualitative_bioactivity_dataset'

    def __str__(self):
        return str(self.ActivityId)


class BioactivityClassificationBenchmark(models.Model):
    """NP-level binary bioactivity labels with target-resolved evidence."""
    NP_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='NP ID', db_index=True)
    canonical_smiles = models.TextField(blank=True, null=True, verbose_name='canonical smiles')
    Bioactivity = models.CharField(max_length=255, blank=True, null=True, verbose_name='bioactivity')
    Label = models.CharField(max_length=255, blank=True, null=True, verbose_name='label')
    Total_Target_Count = models.CharField(max_length=255, blank=True, null=True, verbose_name='total target count')
    Positive_Target_Count = models.CharField(max_length=100, blank=True, null=True, verbose_name='positive target count')
    Negative_Target_Count = models.CharField(max_length=100, blank=True, null=True, verbose_name='negative target count')
    Uncertain_Target_Count = models.CharField(max_length=255, blank=True, null=True, verbose_name='uncertain target count')
    Positive_Target_Ids = models.TextField(blank=True, null=True, verbose_name='positive target IDs')
    Negative_Target_Ids = models.TextField(blank=True, null=True, verbose_name='negative target IDs')
    Uncertain_Target_Ids = models.TextField(blank=True, null=True, verbose_name='uncertain target IDs')
    Mixed_Evidence = models.CharField(max_length=80, blank=True, null=True, verbose_name='mixed evidence')
    Total_Record_Count = models.CharField(max_length=80, blank=True, null=True, verbose_name='total record count')
    Positive_Record_Count = models.CharField(max_length=80, blank=True, null=True, verbose_name='positive record count')
    Negative_Record_Count = models.CharField(max_length=80, blank=True, null=True, verbose_name='negative record count')
    Uncertain_Record_Count = models.CharField(max_length=80, blank=True, null=True, verbose_name='uncertain record count')

    class Meta:
        managed = False
        db_table = 'bioactivity_classification_benchmark'

    def __str__(self):
        return f"{self.NP_Id} - {self.Bioactivity}"


class NpsAdmet(models.Model):
    NP_Id = models.CharField(primary_key=True, max_length=20, verbose_name='NP ID',db_index=True)
    Caco_2 = models.CharField(max_length=50, blank=True, null=True, verbose_name='Caco-2')
    MDCK = models.CharField(max_length=50, blank=True, null=True, verbose_name='MDCK')
    Pgp_inh = models.CharField(max_length=50, blank=True, null=True, verbose_name='P-gp inhibitor')
    Pgp_sub = models.CharField(max_length=50, blank=True, null=True, verbose_name='P-gp substrate')
    HIA = models.CharField(max_length=50, blank=True, null=True, verbose_name='HIA')
    F_20 = models.CharField(max_length=50, blank=True, null=True, verbose_name='F 20%')
    F_30 = models.CharField(max_length=50, blank=True, null=True, verbose_name='F 30%')
    BBB = models.CharField(max_length=50, blank=True, null=True, verbose_name='BBB')
    PPB = models.CharField(max_length=50, blank=True, null=True, verbose_name='PPB')
    logVDss = models.CharField(max_length=50, blank=True, null=True, verbose_name='logVDss')
    Fu = models.CharField(max_length=50, blank=True, null=True, verbose_name='Fu')
    CYP1A2_inh = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP1A2 inhibitor')
    CYP1A2_sub = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP1A2 substrate')
    CYP2C19_inh = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP2C19 inhibitor')
    CYP2C19_sub = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP2C19 substrate')
    CYP2C9_inh = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP2C9 inhibitor')
    CYP2C9_sub = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP2C9 substrate')
    CYP2D6_inh = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP2D6 inhibitor')
    CYP2D6_sub = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP2D6 substrate')
    CYP3A4_inh = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP3A4 inhibitor')
    CYP3A4_sub = models.CharField(max_length=50, blank=True, null=True, verbose_name='CYP3A4 substrate')
    CL = models.CharField(max_length=50, blank=True, null=True, verbose_name='Clearance')
    T12 = models.CharField(max_length=50, blank=True, null=True, verbose_name='Half-life (T1/2)')
    hERG = models.CharField(max_length=50, blank=True, null=True, verbose_name='hERG')
    H_HT = models.CharField(max_length=50, blank=True, null=True, verbose_name='H-HT')
    DILI = models.CharField(max_length=50, blank=True, null=True, verbose_name='DILI')
    Ames = models.CharField(max_length=50, blank=True, null=True, verbose_name='Ames test')
    ROA = models.CharField(max_length=50, blank=True, null=True, verbose_name='Route of Administration')
    FDAMDD = models.CharField(max_length=50, blank=True, null=True, verbose_name='FDA MDD')
    SkinSen = models.CharField(max_length=50, blank=True, null=True, verbose_name='Skin Sensitization')
    Carcinogenicity = models.CharField(max_length=50, blank=True, null=True, verbose_name='Carcinogenicity')
    EC = models.CharField(max_length=50, blank=True, null=True, verbose_name='EC')
    EI = models.CharField(max_length=50, blank=True, null=True, verbose_name='EI')

    class Meta:
        db_table = 'nps_admet'  # 显式指定数据库表名

    def __str__(self):
        return self.NP_Id

class NpsChemicalClassification(models.Model):
    NP_Id = models.CharField(primary_key=True, max_length=20, verbose_name='NP ID',db_index=True)
    chemical_class = models.CharField(max_length=100, blank=True, null=True, verbose_name='chemical class')
    chemical_sub_class = models.CharField(max_length=80, blank=True, null=True, verbose_name='chemical sub class')
    chemical_super_class = models.CharField(max_length=80, blank=True, null=True, verbose_name='chemical super class')
    direct_parent_classification = models.CharField(max_length=80, blank=True, null=True, verbose_name='direct parent classification')

    class Meta:
        db_table = 'nps_chemical_classification'  # 显式指定数据库表名

    def __str__(self):
        return self.NP_Id

class NpsNpClassification(models.Model):
    NP_Id = models.CharField(primary_key=True, max_length=20, verbose_name='NP ID',db_index=True)
    np_classifier_pathway = models.CharField(max_length=50, blank=True, null=True, verbose_name='np classifier pathway')
    np_classifier_superclass = models.CharField(max_length=50, blank=True, null=True, verbose_name='np classifier superclass')
    np_classifier_class = models.CharField(max_length=100, blank=True, null=True, verbose_name='np classifier class')
    np_classifier_is_glycoside = models.CharField(max_length=10, blank=True, null=True, verbose_name='np classifier is glycoside')

    class Meta:
        db_table = 'nps_np_classification'  # 显式指定数据库表名

    def __str__(self):
        return self.NP_Id

class NpsPhysiChemProperties(models.Model):
    NP_Id = models.CharField(primary_key=True, max_length=20, verbose_name='NP ID',db_index=True)
    NP_Name = models.TextField(blank=True, null=True, verbose_name='NP Name')
    COCONUTId = models.CharField(max_length=20, blank=True, null=True, verbose_name='COCONUT ID')
    CHEMBLId = models.CharField(max_length=20, blank=True, null=True, verbose_name='ChEMBL ID')
    PubChemId = models.CharField(max_length=255, blank=True, null=True, verbose_name='PubChem ID')
    Molecular_Formula = models.TextField(blank=True, null=True, verbose_name='Molecular Formula')
    Molecular_Weight = models.FloatField(blank=True, null=True, verbose_name='Molecular Weight')
    canonical_smiles = models.TextField(blank=True, null=True, verbose_name='canonical smiles')
    Standard_InChI = models.TextField(blank=True, null=True, verbose_name='Standard InChI')
    Standard_InChI_Key = models.TextField(blank=True, null=True, verbose_name='Standard InChI Key')
    Iupac_name = models.TextField(blank=True, null=True, verbose_name='IUPAC Name')
    Synonyms = models.TextField(blank=True, null=True, verbose_name='Synonyms')
    Total_atom_number = models.IntegerField(blank=True, null=True, verbose_name='Total atom number')
    Aromatic_Ring_Count = models.IntegerField(blank=True, null=True, verbose_name='Aromatic Ring Count')
    Rotatable_Bond_count = models.IntegerField(blank=True, null=True, verbose_name='Rotatable Bond count')
    Minimal_number_of_rings = models.IntegerField(blank=True, null=True, verbose_name='Minimal number of rings')
    Alogp = models.FloatField(blank=True, null=True, verbose_name='Alogp')
    TopoPSA = models.FloatField(blank=True, null=True, verbose_name='TopoPSA')
    Fsp3 = models.FloatField(blank=True, null=True, verbose_name='Fsp3')
    Hydrogen_Bond_Acceptor_Count = models.IntegerField(blank=True, null=True, verbose_name='Hydrogen Bond Acceptor Count')
    Hydrogen_Bond_Donor_Count = models.IntegerField(blank=True, null=True, verbose_name='Hydrogen Bond Donor Count')
    Heavy_atom_number = models.IntegerField(blank=True, null=True, verbose_name='Heavy atom number')
    num_species = models.IntegerField(blank=True, null=True,verbose_name='num_species')
    num_target = models.IntegerField(blank=True, null=True, verbose_name='num_target')
    num_bioactivities = models.IntegerField(blank=True, null=True, verbose_name='num_bioactivities')
    # 预计算的ECFP6分子指纹 (binary format for fast similarity search)
    morgan_fp_binary = models.BinaryField(blank=True, null=True, verbose_name='Morgan Fingerprint Binary')

    class Meta:
        db_table = 'nps_physi_chem_properties'  # 显式指定数据库表名

    def __str__(self):
        return self.NP_Id

class NpsApprovedDrug(models.Model):
    Drug_Id = models.CharField(primary_key=True, max_length=20, verbose_name='Drug ID',db_index=True)
    Drug_Name = models.TextField(blank=True, null=True, verbose_name='Drug Name')
    Drug_INCHI = models.TextField(blank=True, null=True, verbose_name='Drug INCHI')
    Drug_Smiles = models.TextField(blank=True, null=True, verbose_name='Drug Smiles')
    sdf_2d = models.TextField(blank=True, null=True, verbose_name='Sdf 2d')
    # 预计算的ECFP6分子指纹 (binary format for fast similarity search)
    morgan_fp_binary = models.BinaryField(blank=True, null=True, verbose_name='Morgan Fingerprint Binary')

    class Meta:
        db_table = 'nps_approved_drug'  # 显式指定数据库表名

    def __str__(self):
        return self.Drug_Id

class NpsOrganism(models.Model):
    Organism_Id = models.CharField(primary_key=True, max_length=20, verbose_name='Organism ID',db_index=True)
    Organism_Name = models.TextField(blank=True, null=True, verbose_name='Organism Name')  # 对应 mediumtext
    Tax_Id = models.CharField(max_length=255, blank=True, null=True, verbose_name='Tax ID')
    Level = models.CharField(max_length=255, blank=True, null=True, verbose_name='Level')
    Direct_Parent = models.CharField(max_length=255, blank=True, null=True, verbose_name='Direct Parent')
    Kingdom = models.CharField(max_length=255, blank=True, null=True, verbose_name='Kingdom')
    Phylum = models.CharField(max_length=255, blank=True, null=True, verbose_name='Phylum')
    Class = models.CharField(max_length=255, blank=True, null=True, verbose_name='Class')
    Order = models.CharField(max_length=255, blank=True, null=True, verbose_name='Order')
    Family = models.CharField(max_length=255, blank=True, null=True, verbose_name='Family')
    Genus = models.CharField(max_length=255, blank=True, null=True, verbose_name='Genus')
    Species = models.TextField(blank=True, null=True, verbose_name='Species')
    Np_count = models.BigIntegerField(blank=True, null=True, verbose_name='Np_count')
    class Meta:
        db_table = 'nps_organism'  # 显式指定数据库表名

    def __str__(self):
        return self.Organism_Id

class NpsSpeciesSource(models.Model):
    SS_Id = models.CharField(primary_key=True,max_length=20, verbose_name='SS ID')
    NP_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='NP ID',db_index=True)
    Organism_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='Organism ID',db_index=True)
    Collected_Database = models.CharField(max_length=20, blank=True, null=True, verbose_name='collected database')
    Collected_Database_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='collected database ID')

    class Meta:
        db_table = 'nps_species_source'  # 显式指定数据库表名

    def __str__(self):
        return self.SS_Id

class NpsTargetCellline(models.Model):
    Target_CellLine_Id = models.CharField(primary_key=True, max_length=20, verbose_name='Target CellLine ID')
    Target_CellLine_Name = models.CharField(max_length=80, blank=True, null=True, verbose_name='Target CellLine Name')
    CHEMBL_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='ChEMBL ID')
    Target_Type = models.CharField(max_length=10, blank=True, null=True, verbose_name='Target Type')
    Category = models.TextField(blank=True, null=True, verbose_name='Category')
    Description = models.TextField(blank=True, null=True, verbose_name='Description')
    Synonyms = models.TextField(blank=True, null=True, verbose_name='Synonyms')
    Target_Organism_ID = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target Organism ID')
    Target_Organism_Name = models.CharField(max_length=80, blank=True, null=True, verbose_name='Target Organism Name')
    Cellosaurus_ID = models.CharField(max_length=20, blank=True, null=True, verbose_name='Cellosaurus ID')
    Cell_Line_Ontology = models.CharField(max_length=20, blank=True, null=True, verbose_name='Cell Line Ontology')
    Experimental_Factor_Ontology = models.CharField(max_length=20, blank=True, null=True, verbose_name='Experimental Factor Ontology')
    num_nps = models.BigIntegerField(blank=True, null=True, verbose_name='num_nps')
    num_bioactivities = models.BigIntegerField(blank=True, null=True, verbose_name='num_bioactivities')

    class Meta:
        db_table = 'nps_target_cellline'  # 显式指定数据库表名

    def __str__(self):
        return self.Target_CellLine_Id

class NpsTargetData(models.Model):
    NT_Id = models.CharField(primary_key=True, max_length=20, verbose_name='NT ID',db_index=True)
    NP_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='NP ID',db_index=True)
    Target_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target ID')
    Target_Name = models.CharField(max_length=255, blank=True, null=True, verbose_name='Target Name')
    Target_Type = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target Type')
    Target_Organism_Name = models.CharField(max_length=255, blank=True, null=True, verbose_name='Target Organism Name')

    class Meta:
        db_table = 'nps_target_data'  # 显式指定数据库表名

    def __str__(self):
        return self.NT_Id

class NpsTargetOrganism(models.Model):
    Target_Organism_Id = models.CharField(primary_key=True, max_length=20, verbose_name='Target Organism ID',db_index=True)
    Target_Organism_Name = models.CharField(max_length=255, blank=True, null=True, verbose_name='Target Organism Name')
    Target_Type = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target Type')
    Tax_ID = models.CharField(max_length=20, blank=True, null=True, verbose_name='Tax ID')
    Superkingdom = models.CharField(max_length=255, blank=True, null=True, verbose_name='Superkingdom')
    Kingdom = models.CharField(max_length=255, blank=True, null=True, verbose_name='Kingdom')
    Phylum = models.CharField(max_length=255, blank=True, null=True, verbose_name='Phylum')
    Class = models.CharField(max_length=255, blank=True, null=True, verbose_name='Class')
    Order = models.CharField(max_length=255, blank=True, null=True, verbose_name='Order')
    Family = models.CharField(max_length=255, blank=True, null=True, verbose_name='Family')
    Genus = models.CharField(max_length=255, blank=True, null=True, verbose_name='Genus')
    num_nps = models.BigIntegerField(blank=True, null=True, verbose_name='num_nps')
    num_bioactivities = models.BigIntegerField(blank=True, null=True, verbose_name='num_bioactivities')

    class Meta:
        db_table = 'nps_target_organism'  # 显式指定数据库表名

    def __str__(self):
        return self.Target_Organism_Id

from django.db import models

class NpsTargetOther(models.Model):
    Target_Other_Id = models.CharField(primary_key=True, max_length=20, verbose_name='Target Other ID',db_index=True)
    Target_Other_Name = models.CharField(max_length=100, blank=True, null=True, verbose_name='Target Other Name')
    Target_Type = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target Type')
    Target_Organism_ID = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target Organism ID')
    Target_Organism_Name = models.CharField(max_length=50, blank=True, null=True, verbose_name='Target Organism Name')
    CHEMBL_Id = models.CharField(max_length=50, blank=True, null=True, verbose_name='CHEMBL ID')
    num_nps = models.BigIntegerField(blank=True, null=True, verbose_name='num_nps')
    num_bioactivities = models.BigIntegerField(blank=True, null=True, verbose_name='num_bioactivities')

    class Meta:
        db_table = 'nps_target_other'  # 显式指定数据库表名

    def __str__(self):
        return self.Target_Other_Id

class NpsTargetProtein(models.Model):
    Target_Protein_Id = models.CharField(primary_key=True, max_length=20, verbose_name='Target Protein ID',db_index=True)
    Target_Protein_Name = models.CharField(max_length=255, blank=True, null=True, verbose_name='Target Protein Name')
    Target_Type = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target Type')
    Target_Organism_ID = models.CharField(max_length=20, blank=True, null=True, verbose_name='Target Organism ID')
    Target_Organism_Name = models.CharField(max_length=255, blank=True, null=True, verbose_name='Target Organism Name')
    UniProt_ID = models.TextField(blank=True, null=True, verbose_name='UniProt ID')
    Protein_family = models.TextField(blank=True, null=True, verbose_name='Protein Family')
    num_nps = models.BigIntegerField(blank=True, null=True, verbose_name='num_nps')
    num_bioactivities = models.BigIntegerField(blank=True, null=True, verbose_name='num_bioactivities')

    class Meta:
        db_table = 'nps_target_protein'  # 显式指定数据库表名

    def __str__(self):
        return self.Target_Protein_Id

class NpsTargetProteinClassification(models.Model):
    Protein_classfication_Id = models.CharField(primary_key=True,max_length=20, verbose_name='Protein Classfication ID')
    Target_Protein_Id = models.CharField(max_length=20, verbose_name='Target Protein ID')
    protein_classification = models.TextField(blank=True, null=True, verbose_name='Protein Classification')

    class Meta:
        db_table = 'nps_target_protein_classification'

    def __str__(self):
        return self.Protein_classfication_Id

class NPS2D(models.Model):
    NP_Id = models.CharField(primary_key=True,max_length=20, verbose_name='NP ID',db_index=True)
    sdf = models.TextField(verbose_name='2d')  # Django 的 TextField 默认映射为 MySQL 的 LONGTEXT（可配置）

    class Meta:
        db_table = 'nps_2d'

    def __str__(self):
        return self.NP_Id


class NPS3D(models.Model):
    NP_Id = models.CharField(primary_key=True, max_length=20, verbose_name='NP ID',db_index=True)
    sdf = models.TextField(verbose_name='3d')  # Django 的 TextField 默认映射为 MySQL 的 LONGTEXT（可配置）

    class Meta:
        db_table = 'nps_3d'

    def __str__(self):
        return self.NP_Id

class NpsGeneexpression(models.Model):
    Id = models.CharField(primary_key=True, max_length=20, verbose_name='Id', db_index=True)
    Sig_Id = models.CharField(max_length=50, blank=True, null=True,verbose_name='Sig ID')
    NP_Id = models.CharField(max_length=20, blank=True, null=True, verbose_name='NP ID',db_index=True)
    cell_name = models.CharField(max_length=50, blank=True, null=True, verbose_name='Cell Name')
    pert_dose = models.CharField(max_length=10, blank=True, null=True, verbose_name='Pert Dose')
    pert_time = models.CharField(max_length=10, blank=True, null=True, verbose_name='Pert Time')
    allgene = models.TextField(blank=True, null=True, verbose_name='All Gene')        # 对应 longtext
    differgene = models.IntegerField(blank=True, null=True, verbose_name='Differ Gene')  # 对应 longtext
    reference = models.CharField(max_length=10, blank=True, null=True, verbose_name='reference')
    class Meta:
        db_table = 'nps_geneexpression'  # 显式指定数据库表名

    def __str__(self):
        return self.Id

class NpsGoenrichment(models.Model):
    Sig_Id = models.CharField(primary_key=True, max_length=50, verbose_name='Sig Id', db_index=True)
    go_all = models.TextField(blank=True, null=True, verbose_name='Go All')        # 对应 longtext
    go_up = models.TextField(blank=True, null=True, verbose_name='Go UP')
    go_down = models.TextField(blank=True, null=True, verbose_name='Go DOWN')
    class Meta:
        db_table = 'nps_goenrichment'  # 显式指定数据库表名

    def __str__(self):
        return self.Sig_Id

class NpsGsea(models.Model):
    Sig_Id = models.CharField(primary_key=True, max_length=50, verbose_name='Sig Id', db_index=True)
    pathway_kegg = models.TextField(blank=True, null=True, verbose_name='Pathway Kegg')        # 对应 longtext
    pathway_biocarta = models.TextField(blank=True, null=True, verbose_name='Pathway Biocarta')
    pathway_reactome = models.TextField(blank=True, null=True, verbose_name='Pathway Reactome')
    pathway_wikipathways = models.TextField(blank=True, null=True, verbose_name='Pathway Wikipathways')
    class Meta:
        db_table = 'nps_gsea'  # 显式指定数据库表名

    def __str__(self):
        return self.Sig_Id
class NpsGseaTf(models.Model):
    Sig_Id = models.CharField(primary_key=True, max_length=50, verbose_name='Sig Id', db_index=True)
    pathway_tf = models.TextField(blank=True, null=True, verbose_name='Pathway TF')        # 对应 longtext
    class Meta:
        db_table = 'nps_gsea_tf'  # 显式指定数据库表名

    def __str__(self):
        return self.Sig_Id


from django.db import models

class NpsBioactivityNum(models.Model):
    Id = models.AutoField(primary_key=True, verbose_name='ID')
    Bioactivity = models.CharField(max_length=255, blank=True, null=True, verbose_name='Bioactivity')
    NP_Id = models.CharField(max_length=255, blank=True, null=True, verbose_name='NP ID', db_index=True)
    Target_Id = models.CharField(max_length=255, blank=True, null=True, verbose_name='Target ID', db_index=True)

    class Meta:
        db_table = 'nps_bioactivity_num'  # 显式指定数据库表名

    def __str__(self):
        return str(self.Id)


class ZhangscoreTask(models.Model):
    """Zhangscore查询任务模型"""
    STATUS_CHOICES = [
        ('pending', 'Pending'),
        ('processing', 'Processing'),
        ('completed', 'Completed'),
        ('failed', 'Failed'),
    ]
    
    task_id = models.CharField(max_length=100, primary_key=True, verbose_name='Task ID')
    email = models.EmailField(verbose_name='Email')
    up_regulated_genes = models.TextField(blank=True, null=True, verbose_name='Up-regulated Genes')
    down_regulated_genes = models.TextField(blank=True, null=True, verbose_name='Down-regulated Genes')
    status = models.CharField(max_length=20, choices=STATUS_CHOICES, default='pending', verbose_name='Status')
    output_file = models.CharField(max_length=1000, blank=True, null=True, verbose_name='Output File')
    error_message = models.TextField(blank=True, null=True, verbose_name='Error Message')
    created_at = models.DateTimeField(auto_now_add=True, verbose_name='Created At')
    updated_at = models.DateTimeField(auto_now=True, verbose_name='Updated At')
    completed_at = models.DateTimeField(blank=True, null=True, verbose_name='Completed At')
    
    class Meta:
        db_table = 'zhangscore_task'
        verbose_name = 'Zhangscore Task'
        verbose_name_plural = 'Zhangscore Tasks'
        ordering = ['-created_at']
    
    def __str__(self):
        return f"{self.task_id} - {self.email} - {self.status}"


class DTAPredictionTask(models.Model):
    """DTA (Drug-Target Affinity) 预测任务模型"""
    STATUS_CHOICES = [
        ('pending', 'Pending'),
        ('processing', 'Processing'),
        ('completed', 'Completed'),
        ('failed', 'Failed'),
    ]
    
    task_id = models.CharField(max_length=100, primary_key=True, verbose_name='Task ID')
    smiles = models.TextField(verbose_name='SMILES')
    dataset_name = models.CharField(max_length=50, verbose_name='Dataset Name')
    conditional_affinity = models.FloatField(default=6.0, verbose_name='Conditional Affinity')
    top_n = models.IntegerField(verbose_name='Top N')
    status = models.CharField(max_length=20, choices=STATUS_CHOICES, default='pending', verbose_name='Status')
    result_data = models.TextField(blank=True, null=True, verbose_name='Result Data')  # JSON格式存储结果
    error_message = models.TextField(blank=True, null=True, verbose_name='Error Message')
    created_at = models.DateTimeField(auto_now_add=True, verbose_name='Created At')
    updated_at = models.DateTimeField(auto_now=True, verbose_name='Updated At')
    completed_at = models.DateTimeField(blank=True, null=True, verbose_name='Completed At')
    
    class Meta:
        db_table = 'dta_prediction_task'
        verbose_name = 'DTA Prediction Task'
        verbose_name_plural = 'DTA Prediction Tasks'
        ordering = ['-created_at']
    
    def __str__(self):
        return f"{self.task_id} - {self.dataset_name} - {self.status}"


class DTIPredictionTask(models.Model):
    """DTI (Drug-Target Interaction) 预测任务模型"""
    STATUS_CHOICES = [
        ('pending', 'Pending'),
        ('processing', 'Processing'),
        ('completed', 'Completed'),
        ('failed', 'Failed'),
    ]
    
    task_id = models.CharField(max_length=100, primary_key=True, verbose_name='Task ID')
    smiles = models.TextField(verbose_name='SMILES')
    top_n = models.IntegerField(verbose_name='Top N')
    status = models.CharField(max_length=20, choices=STATUS_CHOICES, default='pending', verbose_name='Status')
    result_data = models.TextField(blank=True, null=True, verbose_name='Result Data')  # JSON格式存储结果
    error_message = models.TextField(blank=True, null=True, verbose_name='Error Message')
    created_at = models.DateTimeField(auto_now_add=True, verbose_name='Created At')
    updated_at = models.DateTimeField(auto_now=True, verbose_name='Updated At')
    completed_at = models.DateTimeField(blank=True, null=True, verbose_name='Completed At')
    
    class Meta:
        db_table = 'dti_prediction_task'
        verbose_name = 'DTI Prediction Task'
        verbose_name_plural = 'DTI Prediction Tasks'
        ordering = ['-created_at']
    
    def __str__(self):
        return f"{self.task_id} - {self.status}"



