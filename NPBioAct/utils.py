# -- coding: utf-8 --
# author : TangQiang
# time   : 2024/4/10
# email  : tangqiang.0701@gmail.com
# file   : utils.py

from django.db.models import Q
from django.urls import reverse
from urllib.parse import urlencode
from . models import (
    NpsPhysiChemProperties,
    NpsOrganism,
    NpsTargetCellline,
    NpsTargetOrganism,
    NpsTargetOther,
    NpsTargetProtein,
    NpsBioactivityNum,
    NpsGeneexpression,
)
import re

try:
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem
    # New-style fingerprint generator (preferred in recent RDKit versions)
    try:  # pragma: no cover - optional dependency within RDKit
        from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
    except ImportError:  # Older RDKit versions without rdFingerprintGenerator
        GetMorganGenerator = None
except ImportError:  # pragma: no cover - handled gracefully at runtime
    Chem = None
    DataStructs = None
    AllChem = None
    GetMorganGenerator = None


class StructureSearchError(Exception):
    """Raised when structure similarity search cannot be completed."""
    pass


def searchNpsData(searchTerm):
    """
    搜索NPS相关数据（优化版本）
    搜索范围：
    - nps_physi_chem_properties表的NP_Id、NP_Name
    - nps_organism表的Organism_Id、Organism_Name
    - nps_target_cellline表的Target_CellLine_Id、Target_CellLine_Name
    - nps_target_organism表的Target_Organism_Id、Target_Organism_Name
    - nps_target_other表的Target_Other_Id、Target_Other_Name
    - nps_target_protein表的Target_Protein_Id、Target_Protein_Name
    
    性能优化：
    - 使用 only() 限制查询字段
    - 使用 values() 直接返回字典
    - 限制每个类型的返回数量为10条
    - 如果 searchTerm 为空或 'All'/'ALL'，直接返回空结果
    """
    results = []
    
    # 如果搜索词为空或 'All'/'ALL'，直接返回空结果
    if not searchTerm or searchTerm.upper() in ('ALL', 'ALL'):
        return results, {'total': 0}
    
    # 优化：如果搜索词太短（少于2个字符），限制查询数量以避免性能问题
    limit = 10 if len(searchTerm) >= 2 else 5
    
    # 搜索自然产物（优化：使用 only() 限制字段）
    # Natural Product Name / ID 需要精确匹配，不区分大小写
    np_results = NpsPhysiChemProperties.objects.filter(
        Q(NP_Id__iexact=searchTerm) | Q(NP_Name__iexact=searchTerm)
    ).only('NP_Id', 'NP_Name').values('NP_Id', 'NP_Name')[:limit]
    
    for np in np_results:
        results.append({
            'type': 'natural_product',
            'id': np['NP_Id'],
            'name': np['NP_Name'] or np['NP_Id'],
            'url': reverse('NPBioAct:compound_detail', kwargs={'np_id': np['NP_Id']})
        })
    
    # 搜索生物体（优化：使用 only() 限制字段）
    organism_results = NpsOrganism.objects.filter(
        Q(Organism_Id__icontains=searchTerm) | Q(Organism_Name__icontains=searchTerm)
    ).only('Organism_Id', 'Organism_Name').values('Organism_Id', 'Organism_Name')[:limit]
    
    for organism in organism_results:
        results.append({
            'type': 'organism',
            'id': organism['Organism_Id'],
            'name': organism['Organism_Name'] or organism['Organism_Id'],
            'url': reverse('NPBioAct:organism_detail', kwargs={'organism_id': organism['Organism_Id']})
        })
    
    # 搜索细胞系（优化：使用 only() 限制字段）
    cellline_results = NpsTargetCellline.objects.filter(
        Q(Target_CellLine_Id__icontains=searchTerm) | Q(Target_CellLine_Name__icontains=searchTerm)
    ).only('Target_CellLine_Id', 'Target_CellLine_Name').values('Target_CellLine_Id', 'Target_CellLine_Name')[:limit]
    
    for cellline in cellline_results:
        results.append({
            'type': 'target_cellline',
            'id': cellline['Target_CellLine_Id'],
            'name': cellline['Target_CellLine_Name'] or cellline['Target_CellLine_Id'],
            'url': reverse('NPBioAct:cellline_detail', kwargs={'target_id': cellline['Target_CellLine_Id']})
        })
    
    # 搜索目标生物体（优化：使用 only() 限制字段）
    target_organism_results = NpsTargetOrganism.objects.filter(
        Q(Target_Organism_Id__icontains=searchTerm) | Q(Target_Organism_Name__icontains=searchTerm)
    ).only('Target_Organism_Id', 'Target_Organism_Name').values('Target_Organism_Id', 'Target_Organism_Name')[:limit]
    
    for target_organism in target_organism_results:
        results.append({
            'type': 'target_organism',
            'id': target_organism['Target_Organism_Id'],
            'name': target_organism['Target_Organism_Name'] or target_organism['Target_Organism_Id'],
            'url': reverse('NPBioAct:target_organism_detail', kwargs={'target_id': target_organism['Target_Organism_Id']})
        })
    
    # 搜索其他目标（优化：使用 only() 限制字段）
    other_results = NpsTargetOther.objects.filter(
        Q(Target_Other_Id__icontains=searchTerm) | Q(Target_Other_Name__icontains=searchTerm)
    ).only('Target_Other_Id', 'Target_Other_Name').values('Target_Other_Id', 'Target_Other_Name')[:limit]
    
    for other in other_results:
        results.append({
            'type': 'target_other',
            'id': other['Target_Other_Id'],
            'name': other['Target_Other_Name'] or other['Target_Other_Id'],
            'url': reverse('NPBioAct:other_detail', kwargs={'target_id': other['Target_Other_Id']})
        })
    
    # 搜索蛋白质（优化：使用 only() 限制字段）
    protein_results = NpsTargetProtein.objects.filter(
        Q(Target_Protein_Id__icontains=searchTerm) | Q(Target_Protein_Name__icontains=searchTerm)
    ).only('Target_Protein_Id', 'Target_Protein_Name').values('Target_Protein_Id', 'Target_Protein_Name')[:limit]
    
    for protein in protein_results:
        results.append({
            'type': 'target_protein',
            'id': protein['Target_Protein_Id'],
            'name': protein['Target_Protein_Name'] or protein['Target_Protein_Id'],
            'url': reverse('NPBioAct:protein_detail', kwargs={'target_id': protein['Target_Protein_Id']})
        })

    # 搜索生物活性（优化：只查询必要字段）
    bioactivity_results = (
        NpsBioactivityNum.objects
        .filter(Q(Bioactivity__icontains=searchTerm))
        .exclude(Bioactivity__isnull=True)
        .exclude(Bioactivity__exact='')
        .only('Bioactivity')
        .values('Bioactivity')
        .distinct()[:limit]
    )

    for bioactivity in bioactivity_results:
        name = bioactivity['Bioactivity']
        results.append({
            'type': 'bioactivity',
            'id': name,
            'name': name,
            'url': f"{reverse('NPBioAct:bioactivity')}?{urlencode({'bioactivity': name})}"
        })
    
    # 搜索Sig_Id（基因表达签名ID）（优化：只查询必要字段）
    sig_id_results = NpsGeneexpression.objects.filter(
        Q(Sig_Id__icontains=searchTerm) | Q(Id__icontains=searchTerm)
    ).exclude(Id__isnull=True).exclude(Id__exact='').only('Id', 'Sig_Id').values('Id', 'Sig_Id').distinct()[:limit]
    
    for sig in sig_id_results:
        # 使用 Id 字段作为显示和跳转的值
        sig_id = sig.get('Id')
        if sig_id:
            results.append({
                'type': 'sig_id',
                'id': sig_id,
                'name': sig_id,
                'url': reverse('NPBioAct:differgene_expression', kwargs={'sig_id': sig_id})
            })
    
    return results, {'total': len(results)}


def parse_sdf_basic(sdf_content):
    """
    解析SDF文件的基本信息
    """
    lines = sdf_content.split('\n')
    mol_name = lines[0].strip() if lines else ''
    
    # 提取分子式
    mol_formula = ''
    for i, line in enumerate(lines):
        if line.strip() == 'M  END':
            # 在M  END之前查找分子式
            for j in range(i-1, max(0, i-10), -1):
                if lines[j].strip().startswith('M  '):
                    mol_formula = lines[j].strip()
                    break
            break
    
    return {
        'name': mol_name,
        'formula': mol_formula
    }


def _build_ecfp6_fingerprint(smiles):
    """
    Build an ECFP6 (Morgan radius=3) fingerprint for a SMILES string.
    Returns None if the SMILES cannot be parsed.
    """
    if not Chem:
        return None

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    # Prefer the modern Morgan fingerprint generator if available to avoid
    # RDKit deprecation warnings about GetMorganFingerprintAsBitVect.
    if GetMorganGenerator is not None:
        gen = GetMorganGenerator(radius=3, fpSize=2048)
        return gen.GetFingerprint(mol)

    # Fallback for older RDKit versions – may emit deprecation warnings
    if AllChem is None:
        return None
    return AllChem.GetMorganFingerprintAsBitVect(mol, radius=3, nBits=2048)


def _fingerprint_from_binary(fp_binary):
    """
    Deserialize a binary fingerprint back to RDKit fingerprint object.
    
    Args:
        fp_binary (bytes): Binary representation of fingerprint
        
    Returns:
        RDKit fingerprint object or None if deserialization fails
    """
    if not fp_binary:
        return None
    
    if not DataStructs:
        return None
    
    try:
        # Create ExplicitBitVect directly from binary data
        fp = DataStructs.ExplicitBitVect(bytes(fp_binary))
        return fp
    except Exception:
        return None


def structure_similarity_search(query_smiles, threshold=0.85, limit=50):
    """
    Perform a similarity search against natural products using RDKit ECFP6 fingerprints.
    
    This optimized version uses precomputed fingerprints stored in the database,
    dramatically reducing search time from ~40 seconds to <5 seconds.

    Args:
        query_smiles (str): SMILES string from the user.
        threshold (float): Minimum Tanimoto similarity (0-1).
        limit (int): Maximum number of hits to return.

    Returns:
        (results, stats) where
            results: list of dicts with keys np_id, name, canonical_smiles,
                     molecular_weight, molecular_formula, similarity,
                     similarity_percent, detail_url
            stats: dict describing the search summary.
    """
    if Chem is None or AllChem is None or DataStructs is None:
        raise StructureSearchError(
            "RDKit is not available on the server. Please install the 'rdkit-pypi' package."
        )

    if not query_smiles:
        raise StructureSearchError("Please provide a valid SMILES string before searching.")

    query_smiles = query_smiles.strip()
    query_fp = _build_ecfp6_fingerprint(query_smiles)
    if query_fp is None:
        raise StructureSearchError("Unable to parse the provided SMILES string.")

    # Query only records that have precomputed fingerprints
    queryset = (
        NpsPhysiChemProperties.objects
        .exclude(morgan_fp_binary__isnull=True)
        .only('NP_Id', 'NP_Name', 'canonical_smiles', 'Molecular_Weight', 
              'Molecular_Formula', 'morgan_fp_binary')
    )

    total_candidates = queryset.count()
    
    # Check if fingerprints have been precomputed
    if total_candidates == 0:
        # Fallback to old method if no precomputed fingerprints exist
        return _structure_similarity_search_fallback(query_smiles, query_fp, threshold, limit)

    matches = []
    evaluated = 0
    
    # Process in batches for memory efficiency
    batch_size = 2000  # Larger batch size since we're just comparing fingerprints
    
    for record in queryset.iterator(chunk_size=batch_size):
        try:
            # Load precomputed fingerprint from binary
            if not record.morgan_fp_binary:
                continue
            
            # Convert binary back to fingerprint object using our helper function
            record_fp = _fingerprint_from_binary(record.morgan_fp_binary)
            if record_fp is None:
                continue
            
            evaluated += 1
            similarity = DataStructs.TanimotoSimilarity(query_fp, record_fp)
            
            if similarity >= threshold:
                matches.append({
                    'np_id': record.NP_Id,
                    'name': record.NP_Name or record.NP_Id,
                    'canonical_smiles': record.canonical_smiles,
                    'molecular_weight': record.Molecular_Weight,
                    'molecular_formula': record.Molecular_Formula,
                    'similarity': similarity,
                    'similarity_percent': round(similarity * 100, 2),
                    'detail_url': reverse('NPBioAct:compound_detail', kwargs={'np_id': record.NP_Id})
                })
        except Exception as e:
            # Skip records with corrupted fingerprints
            continue

    matches.sort(key=lambda item: (-item['similarity'], item['np_id']))
    limited_matches = matches[:limit]

    stats = {
        'threshold': threshold,
        'threshold_percent': round(threshold * 100, 2),
        'total_candidates': total_candidates,
        'evaluated': evaluated,
        'matched': len(matches),
        'returned': len(limited_matches),
    }

    return limited_matches, stats


def _structure_similarity_search_fallback(query_smiles, query_fp, threshold=0.85, limit=50):
    """
    Fallback method when precomputed fingerprints are not available.
    This is the old slower method that computes fingerprints on-the-fly.
    """
    queryset = (
        NpsPhysiChemProperties.objects
        .exclude(canonical_smiles__isnull=True)
        .exclude(canonical_smiles__exact='')
        .only('NP_Id', 'NP_Name', 'canonical_smiles', 'Molecular_Weight', 'Molecular_Formula')
    )

    matches = []
    evaluated = 0

    for record in queryset.iterator(chunk_size=500):
        record_smiles = (record.canonical_smiles or '').strip()
        if not record_smiles:
            continue

        record_fp = _build_ecfp6_fingerprint(record_smiles)
        if record_fp is None:
            continue

        evaluated += 1
        similarity = DataStructs.TanimotoSimilarity(query_fp, record_fp)
        if similarity >= threshold:
            matches.append({
                'np_id': record.NP_Id,
                'name': record.NP_Name or record.NP_Id,
                'canonical_smiles': record_smiles,
                'molecular_weight': record.Molecular_Weight,
                'molecular_formula': record.Molecular_Formula,
                'similarity': similarity,
                'similarity_percent': round(similarity * 100, 2),
                'detail_url': reverse('NPBioAct:compound_detail', kwargs={'np_id': record.NP_Id})
            })

    matches.sort(key=lambda item: (-item['similarity'], item['np_id']))
    limited_matches = matches[:limit]

    stats = {
        'threshold': threshold,
        'threshold_percent': round(threshold * 100, 2),
        'total_candidates': queryset.count(),
        'evaluated': evaluated,
        'matched': len(matches),
        'returned': len(limited_matches),
    }

    return limited_matches, stats


def drug_similarity_search(query_smiles, threshold=0.0, limit=200):
    """
    Perform a similarity search against approved drugs using RDKit ECFP6 fingerprints.
    
    This uses precomputed fingerprints stored in the nps_approved_drug table.

    Args:
        query_smiles (str): SMILES string from the natural product.
        threshold (float): Minimum Tanimoto similarity (0-1).
        limit (int): Maximum number of hits to return.

    Returns:
        (results, stats) where
            results: list of dicts with keys drug_id, drug_name, drug_smiles,
                     similarity, similarity_percent, detail_url
            stats: dict describing the search summary.
    """
    from .models import NpsApprovedDrug
    
    if Chem is None or AllChem is None or DataStructs is None:
        raise StructureSearchError(
            "RDKit is not available on the server. Please install the 'rdkit-pypi' package."
        )

    if not query_smiles:
        raise StructureSearchError("Please provide a valid SMILES string before searching.")

    query_smiles = query_smiles.strip()
    query_fp = _build_ecfp6_fingerprint(query_smiles)
    if query_fp is None:
        raise StructureSearchError("Unable to parse the provided SMILES string.")

    # Query only records that have precomputed fingerprints
    queryset = (
        NpsApprovedDrug.objects
        .exclude(morgan_fp_binary__isnull=True)
        .only('Drug_Id', 'Drug_Name', 'Drug_Smiles', 'morgan_fp_binary')
    )

    total_candidates = queryset.count()
    
    if total_candidates == 0:
        return [], {
            'threshold': threshold,
            'threshold_percent': round(threshold * 100, 2),
            'total_candidates': 0,
            'evaluated': 0,
            'matched': 0,
            'returned': 0,
        }

    matches = []
    evaluated = 0
    
    # Process in batches for memory efficiency
    batch_size = 2000
    
    for record in queryset.iterator(chunk_size=batch_size):
        try:
            # Load precomputed fingerprint from binary
            if not record.morgan_fp_binary:
                continue
            
            # Convert binary back to fingerprint object
            record_fp = _fingerprint_from_binary(record.morgan_fp_binary)
            if record_fp is None:
                continue
            
            evaluated += 1
            similarity = DataStructs.TanimotoSimilarity(query_fp, record_fp)
            
            if similarity >= threshold:
                matches.append({
                    'drug_id': record.Drug_Id,
                    'drug_name': record.Drug_Name or record.Drug_Id,
                    'drug_smiles': record.Drug_Smiles,
                    'similarity': similarity,
                    'similarity_percent': round(similarity * 100, 2),
                    'detail_url': f'https://ttd.idrblab.cn/data/drug/details/{record.Drug_Id}'
                })
        except Exception as e:
            # Skip records with corrupted fingerprints
            continue

    matches.sort(key=lambda item: (-item['similarity'], item['drug_id']))
    limited_matches = matches[:limit]

    stats = {
        'threshold': threshold,
        'threshold_percent': round(threshold * 100, 2),
        'total_candidates': total_candidates,
        'evaluated': evaluated,
        'matched': len(matches),
        'returned': len(limited_matches),
    }

    return limited_matches, stats