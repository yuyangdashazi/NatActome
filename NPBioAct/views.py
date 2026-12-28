from django.shortcuts import render, reverse
from django.http import HttpResponseRedirect, HttpResponse, JsonResponse, StreamingHttpResponse
from django.views.decorators.csrf import csrf_exempt
from django.core.mail import send_mail
from django.views.generic.base import View
from django.core.paginator import Paginator
from django.db.models import Q, Count, Case, When, Value, IntegerField, Subquery, OuterRef
from django.views.decorators.http import require_http_methods
from NatActome import settings
from .utils import (
    parse_sdf_basic,
    searchNpsData,
    structure_similarity_search,
    StructureSearchError,
)
from .services.benchmark_segments import (
    InvalidBenchmarkSelection,
    PAGE_BIOACTIVITIES,
    benchmark_file_sizes,
    bioactivity_leaderboard,
    bioactivity_name_variants,
    build_benchmark_query,
    format_byte_size,
    segment_metadata,
)
from .models import NpsPhysiChemProperties, NpsSpeciesSource, NpsOrganism, NPS2D, NPS3D, NpsNpClassification, NpsAdmet, NpsChemicalClassification, NpsTargetCellline, NpsTargetOrganism, NpsTargetOther, NpsTargetProtein, NpsTargetData, NpsActivityData, NpsGeneexpression, NpsGoenrichment, NpsGsea, NpsGseaTf, NpsBioactivityNum, NpsApprovedDrug, NpsActivityBenchbark, QualitativeBioactivityDataset, BioactivityClassificationBenchmark, ZhangscoreTask, DTAPredictionTask, DTIPredictionTask
import csv
import io
import base64
import json
import math
import numpy as np
import re
import logging
import subprocess
import os
import tempfile
import uuid
import threading
from datetime import datetime
from pathlib import Path
from django.core.mail import EmailMessage
from django.utils import timezone
from django.http import HttpResponse
from django.views.decorators.cache import cache_page
from django.core.cache import cache
from urllib.parse import urlencode
from collections import defaultdict

logger = logging.getLogger(__name__)

# Natural Products browse: kingdoms shown as a single "Others" bucket in filter UI
NP_KINGDOM_DISPLAY_ORDER = [
    'Viridiplantae', 'Fungi', 'Metazoa', 'Bacillati', 'Pseudomonadati',
    'Plantae', 'Chromista', 'Others',
]
NP_KINGDOMS_MERGED_INTO_OTHERS = frozenset({
    'Methanobacteriati', 'Methanobacte', 'Protozoa', 'Bacteria',
    'Thermoproteati', 'Thermotogati', 'Animalia',
})


def aggregate_kingdom_stats_for_natural_products(kingdom_stats, total_count):
    """Merge minor kingdoms into Others; keep display order for filter sidebar."""
    if not kingdom_stats or total_count <= 0:
        return kingdom_stats or []

    by_name = {item['Kingdom']: item for item in kingdom_stats}
    others_count = 0
    for name in list(by_name.keys()):
        if name in NP_KINGDOMS_MERGED_INTO_OTHERS or name == 'Others':
            others_count += by_name[name]['count']
            if name != 'Others':
                del by_name[name]
    if others_count > 0:
        by_name['Others'] = {
            'Kingdom': 'Others',
            'count': others_count,
            'percentage': round(others_count / total_count * 100, 3),
        }

    result = []
    for name in NP_KINGDOM_DISPLAY_ORDER:
        if name in by_name and by_name[name]['count'] > 0:
            result.append(by_name[name])
    for name, item in sorted(by_name.items()):
        if name not in NP_KINGDOM_DISPLAY_ORDER and item['count'] > 0:
            result.append(item)
    return result


def expand_kingdom_filter_values(kingdoms):
    """Expand UI 'Others' to all kingdom names stored in the database."""
    expanded = []
    for k in kingdoms:
        if k == 'Others':
            expanded.extend(sorted(NP_KINGDOMS_MERGED_INTO_OTHERS))
            expanded.append('Others')
        else:
            expanded.append(k)
    return list(dict.fromkeys(expanded))


# Create your views here.

def home(request):
    """
    主页视图
    使用 AJAX API 异步加载统计数据，提升页面加载性能
    """
    context = {
        'hoStyle': "color:#09ffff !important;",
        'seStyle': "",  # 确保Search不被选中
        'smepStyle': "",  # 确保SMEP不被选中
    }
    
    return render(request, 'home.html', context)


def tutorial(request):
    """
    Tutorial/Help文档视图
    """
    context = {
        'coStyle': "color:#09ffff !important;",  # 高亮Help菜单
    }
    return render(request, 'tutorial.html', context)


class HomeDataView(View):
    """
    Home 页面统计数据 AJAX API 端点
    返回 JSON 格式的统计数据供前端异步加载
    """
    def get(self, request):
        try:
            from django.db import connection
            from django.http import JsonResponse
            
            # 获取Natural Products数量
            natural_products_count = NpsPhysiChemProperties.objects.count()
            
            # 获取Targets数量（从四个靶点表统计）
            with connection.cursor() as cursor:
                cursor.execute("""
                    SELECT COUNT(*) FROM (
                        SELECT Target_CellLine_Id FROM nps_target_cellline
                        UNION
                        SELECT Target_Organism_Id FROM nps_target_organism  
                        UNION
                        SELECT Target_Protein_Id FROM nps_target_protein
                        UNION
                        SELECT Target_Other_Id FROM nps_target_other
                    ) as all_targets
                """)
                targets_count = cursor.fetchone()[0]
            
            # 获取Organisms数量na
            organisms_count = NpsOrganism.objects.count()
            
            # 获取Bioactivities数量
            bioactivities_count = NpsBioactivityNum.objects.values('Bioactivity').distinct().count()
            
            # 获取Small Molecule Expression Profiling数量
            expression_count = NpsGeneexpression.objects.count()
            
            return JsonResponse({
                'success': True,
                'data': {
                    'natural_products_count': natural_products_count,
                    'targets_count': targets_count,
                    'organisms_count': organisms_count,
                    'bioactivities_count': bioactivities_count,
                    'expression_count': expression_count,
                }
            })
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)

class HomeSearch(View):
    template_name = 'search.html'

    def _base_context(self):
        # 获取前50种最常见的生物活性类型（使用缓存优化性能）
        # 使用 Django 缓存系统，缓存24小时
        cache_key = 'search_top_bioactivities_50'
        top_bioactivities = cache.get(cache_key)
        
        if top_bioactivities is None:
            try:
                from django.db import connection
                with connection.cursor() as cursor:
                    # 优化：只选择 Bioactivity 字段，ORDER BY COUNT(*) DESC 仍然可以工作
                    cursor.execute("""
                        SELECT Bioactivity
                        FROM nps_bioactivity_num
                        WHERE Bioactivity IS NOT NULL AND Bioactivity != ''
                        GROUP BY Bioactivity
                        ORDER BY COUNT(*) DESC
                        LIMIT 50
                    """)
                    top_bioactivities = [row[0] for row in cursor.fetchall()]
                # 缓存24小时（86400秒）
                cache.set(cache_key, top_bioactivities, 86400)
            except Exception as e:
                # 如果查询失败，使用空列表
                print(f"Error fetching top bioactivities: {e}")
                top_bioactivities = []
                # 即使失败也缓存空列表5分钟，避免频繁查询
                cache.set(cache_key, top_bioactivities, 300)
        
        return {
            'seStyle': "color:#09ffff !important;",
            'smepStyle': "",
            'active_tab': 'property',
            'structure_results': None,
            'structure_stats': None,
            'structure_error': None,
            'structure_message': None,
            'structure_smiles': '',
            'structure_similarity_value': 85,
            'top_bioactivities': top_bioactivities,
        }

    def _render_search(self, request, extra_context=None):
        # 优化：先检查是否有 session feedback，如果没有则使用缓存的 context
        structure_feedback = request.session.pop('structure_feedback', None)
        
        if structure_feedback:
            # 如果有 feedback，需要重新构建 context
            context = self._base_context()
            context.update(structure_feedback)
            if extra_context:
                context.update(extra_context)
        else:
            # 没有 feedback 时，使用缓存的 base context（更快）
            context = self._base_context()
            if extra_context:
                context.update(extra_context)

        return render(request, self.template_name, context)

    def _redirect_with_structure_feedback(self, request, feedback_context):
        """
        Store feedback context in session and redirect to Search page (GET),
        avoiding browser "resubmit form" warnings when refreshing.
        """
        request.session['structure_feedback'] = feedback_context
        request.session.modified = True
        return HttpResponseRedirect(reverse('NPBioAct:search'))

    def get(self, request):
        # 处理 bioactivity autocomplete 请求
        if request.GET.get('action') == 'bioactivity_autocomplete':
            return self._handle_bioactivity_autocomplete(request)
        # 正常的 GET 请求，渲染搜索页面
        return self._render_search(request)

    def _handle_structure_search(self, request):
        smiles = (request.POST.get('smiles') or '').strip()
        similarity_raw = request.POST.get('similarity', '85')
        try:
            similarity_value = int(float(similarity_raw))
        except (TypeError, ValueError):
            similarity_value = 85

        similarity_value = max(0, min(100, similarity_value))
        threshold = similarity_value / 100.0

        # 基础上下文：用于在 search 页面显示错误提示
        base_context = {
            'active_tab': 'structure',
            'structure_smiles': smiles,
            'structure_similarity_value': similarity_value,
        }

        # 没有 SMILES，直接在 Search 页面提示
        if not smiles:
            context = dict(base_context)
            context['structure_error'] = 'Please draw or enter a SMILES string before searching.'
            return self._redirect_with_structure_feedback(request, context)

        try:
            results, stats = structure_similarity_search(smiles, threshold=threshold, limit=50)
        except StructureSearchError as exc:
            context = dict(base_context)
            context['structure_error'] = str(exc)
            return self._redirect_with_structure_feedback(request, context)

        # 没有命中任何相似化合物，也在 Search 页面提示
        if not results:
            context = dict(base_context)
            context['structure_message'] = (
                'No natural products met the selected similarity threshold. '
                'Try lowering the threshold or adjusting the structure.'
            )
            return self._redirect_with_structure_feedback(request, context)

        # 有相似化合物时，跳转到 natural_products 页面，通过 NP_Id 列表筛选展示
        # 提取 NP_Id 列表，并拼接为逗号分隔字符串，放入 URL 参数 np_ids
        np_ids = [item['np_id'] for item in results if item.get('np_id')]
        if not np_ids:
            # 理论上不会发生，但为了安全起见，仍然回到搜索页面
            context = dict(base_context)
            context['structure_message'] = (
                'Structure search completed, but no valid natural product IDs were found.'
            )
            return self._redirect_with_structure_feedback(request, context)

        np_ids_param = ','.join(np_ids)

        # 构造跳转到 natural_products 的 URL，携带 NP_Id 列表和相似度信息
        from django.urls import reverse
        natural_products_url = reverse('NPBioAct:natural_products')
        redirect_url = f"{natural_products_url}?np_ids={np_ids_param}&similarity={similarity_value}"

        return HttpResponseRedirect(redirect_url)

    def _handle_organism_search(self, request):
        """
        Redirect organism searches to the organism browse page with an optional query.
        """
        organism_query = (request.POST.get('organism_name') or '').strip()
        organism_url = reverse('NPBioAct:organism')

        if organism_query:
            params = urlencode({'search': organism_query})
            organism_url = f"{organism_url}?{params}"

        return HttpResponseRedirect(organism_url)

    def _handle_target_search(self, request):
        """
        Redirect target searches to the target browse page with an optional query.
        """
        target_query = (request.POST.get('target_name') or '').strip()
        target_url = reverse('NPBioAct:target')

        if target_query:
            params = urlencode({'search': target_query})
            target_url = f"{target_url}?{params}"

        return HttpResponseRedirect(target_url)

    def _handle_expression_search(self, request):
        """
        Redirect expression profiling searches to the molecular expression page with optional filters.
        """
        sig_id = (request.POST.get('sig_id') or '').strip()
        np_identifier = (request.POST.get('np_identifier') or '').strip()
        # Backwards compatibility in case old field names are still posted
        legacy_np_id = (request.POST.get('np_id') or '').strip()
        legacy_np_name = (request.POST.get('np_name') or '').strip()

        expression_url = reverse('NPBioAct:molecular_expression')
        params = {}

        if sig_id:
            params['sig_id'] = sig_id

        if np_identifier:
            normalized_identifier = np_identifier.strip()
            identifier_upper = normalized_identifier.upper()
            if re.match(r'^(?:NP|NPC)\d+$', identifier_upper):
                params['np_id'] = identifier_upper
            else:
                params['np_name'] = normalized_identifier
        else:
            if legacy_np_id:
                params['np_id'] = legacy_np_id
            if legacy_np_name:
                params['np_name'] = legacy_np_name

        if params:
            expression_url = f"{expression_url}?{urlencode(params)}"

        return HttpResponseRedirect(expression_url)

    def _handle_bioactivity_search(self, request):
        """
        Redirect bioactivity searches to the natural products page with bioactivity filter.
        """
        bioactivity_type = (request.POST.get('bioactivity_type') or '').strip()
        
        natural_products_url = reverse('NPBioAct:natural_products')
        
        if bioactivity_type:
            params = urlencode({'bioactivity': bioactivity_type})
            natural_products_url = f"{natural_products_url}?{params}"
        
        return HttpResponseRedirect(natural_products_url)
    
    def _handle_bioactivity_autocomplete(self, request):
        """
        API endpoint for bioactivity autocomplete suggestions.
        Returns JSON list of bioactivity types matching the query.
        
        This searches ALL bioactivity types from nps_bioactivity_num table,
        which is the same data source used by the bioactivity page (BioactivityDataView).
        The query logic matches exactly what the bioactivity page uses to display bioactivity types.
        """
        query = request.GET.get('q', '').strip()
        limit = int(request.GET.get('limit', 50))  # 增加默认限制到50，显示更多选项
        
        if not query or len(query) < 1:
            return JsonResponse({'suggestions': []})
        
        try:
            from django.core.cache import cache
            from django.db import connection
            
            cache_key = f'bioactivity_autocomplete_{query.lower()}_{limit}'
            suggestions = cache.get(cache_key)
            
            if suggestions is None:
                # 使用与 bioactivity 页面相同的数据源：nps_bioactivity_num 表
                # 使用原生SQL查询所有Bioactivity类型（性能更好）
                # 使用DISTINCT确保返回唯一的Bioactivity值
                # 这与 BioactivityDataView 中使用的数据源完全一致
                with connection.cursor() as cursor:
                    cursor.execute("""
                        SELECT DISTINCT Bioactivity
                        FROM nps_bioactivity_num
                        WHERE Bioactivity IS NOT NULL 
                          AND Bioactivity != ''
                          AND LOWER(Bioactivity) LIKE %s
                        ORDER BY Bioactivity
                        LIMIT %s
                    """, [f'%{query.lower()}%', limit])
                    suggestions = [row[0] for row in cursor.fetchall()]
                
                # 缓存5分钟
                cache.set(cache_key, suggestions, 300)
            
            return JsonResponse({'suggestions': suggestions})
        except Exception as e:
            print(f"Error in bioactivity autocomplete: {e}")
            return JsonResponse({'suggestions': []})

    @csrf_exempt
    def post(self, request):
        searchType = request.POST.get('searchType')
        searchTerm = request.POST.get('searchTerm', 'All')
        if searchTerm == '':
            searchTerm = 'ALL'
        
        if searchType == 'nps_search':
            res, count = searchNpsData(searchTerm)
            return JsonResponse({
                'results': res,
                'count': count,
                'success': True
            })
        elif searchType == 'structure':
            return self._handle_structure_search(request)
        elif searchType == 'organism':
            return self._handle_organism_search(request)
        elif searchType == 'target':
            return self._handle_target_search(request)
        elif searchType == 'expression':
            return self._handle_expression_search(request)
        elif searchType == 'bioactivity':
            return self._handle_bioactivity_search(request)
        
        return JsonResponse({
            'results': [],
            'count': {'total': 0},
            'success': False,
            'error': 'Only nps_search, structure, organism, target, expression, and bioactivity search are supported'
        })

class BrowseView(View):
    def get(self, request):
        return render(request, 'browse.html', {
            'brStyle': "color:#09ffff !important;",
            'title': 'Browse',
        })

    @csrf_exempt
    def post(self, request):
        # 只支持nps_search类型
        return JsonResponse({
            'results': [],
            'count': {'total': 0},
            'success': False,
            'error': 'Only nps_search is supported'
        })
class ContactView(View):
    def get(self, request):
        return render(request, 'contact.html', {'coStyle': "color:#09ffff !important;"})

    @csrf_exempt
    def post(self, request):
        try:
            subject = "NatActome Question: "
            name = "Name: " + str(request.POST.get('inputName', ''))
            email = "Email: " + str(request.POST.get('inputEmail', ''))
            institution = "Institution/Company: " + str(request.POST.get('inputInstitution', ''))
            department = "Department/Group: " + str(request.POST.get('inputDepartment', ''))
            position = "Position: " + str(request.POST.get('inputPosition', ''))
            research_area = "Research Area: " + str(request.POST.get('inputResearchArea', ''))
            message = "Message: " + str(request.POST.get('inputMessage', ''))
            msg = '\r\n'.join([name, email, institution, department, position, research_area, message])
            
            # 验证邮件配置
            if not hasattr(settings, 'EMAIL_HOST_USER') or not settings.EMAIL_HOST_USER:
                raise ValueError("EMAIL_HOST_USER is not configured")
            
            # 发送邮件，fail_silently=False 以便捕获错误
            send_mail(
                subject, 
                msg, 
                from_email=settings.EMAIL_HOST_USER,
                recipient_list=["1526689378@qq.com"],
                fail_silently=False
            )
            return render(request, 'contact.html', {'msg': 'OK', 'coStyle': "color:#09ffff !important;"})
        except Exception as e:
            # Log the error for debugging
            import logging
            logger = logging.getLogger(__name__)
            logger.error(f"Error sending contact email: {e}", exc_info=True)
            # 打印错误到控制台以便调试
            print(f"Contact form error: {e}")
            print(f"Error type: {type(e).__name__}")
            return render(request, 'contact.html', {'msg': 'ERROR', 'coStyle': "color:#09ffff !important;"})


class DownloadView(View):
    def get(self, request):
        """
        下载页面视图，使用静态文件大小
        """
        # 静态文件大小（基于 local database 估计值）
        file_sizes = {
            '2d_sdf': '53.99 MB',
            '3d_sdf': '133.22 MB',
            'properties': '43.01 MB',
            'species_source': '32.17 MB',
            'targets_organism': '274.47 KB',
            'targets_cellline': '300.01 KB',
            'targets_protein': '1.04 MB',
            'targets_other': '23.76 KB',
            'bioactivity_brief': '28.29 MB',
            'degs': '8.01 GB'
        }
        
        # 生物活性类型和分段数据（与 Download 页 Filter 一致，共 10 种）
        bioactivity_types = list(PAGE_BIOACTIVITIES)

        # 分段阈值规则统一由 services/benchmark_segments 提供，避免界面与下载逻辑不一致
        segments = segment_metadata()

        # 数据集大小按当前表内容实时估算（表结构/数据变化后不再是写死的静态值），
        # 结果缓存 1 小时，避免每次打开下载页都重算；计算失败时降级为 '-'。
        benchmark_sizes = cache.get('benchmark_dataset_file_sizes_v2')
        if benchmark_sizes is None:
            try:
                benchmark_sizes = benchmark_file_sizes()
            except Exception as exc:
                logger.warning('Unable to compute benchmark dataset sizes: %s', exc)
                benchmark_sizes = {}
            cache.set('benchmark_dataset_file_sizes_v2', benchmark_sizes, 3600)
        
        # 生成所有组合
        activity_combinations = []
        for bioactivity in bioactivity_types:
            for segment in segments:
                activity_combinations.append({
                    'bioactivity': bioactivity,
                    'segment': segment['id'],
                    'range_label': segment['label'],
                    'range_description': segment['description'],
                    'size': benchmark_sizes.get(bioactivity, {}).get(segment['id'], '-')
                })
        
        new_sizes = cache.get('new_dataset_file_sizes_v1')
        if new_sizes is None:
            try:
                new_sizes = new_dataset_file_sizes()
            except Exception as exc:
                logger.warning('Unable to compute new dataset file sizes: %s', exc)
                new_sizes = {'qualitative': '-', 'classification': '-'}
            cache.set('new_dataset_file_sizes_v1', new_sizes, 3600)

        context = {
            'coStyle': "color:#09ffff !important;",
            'file_sizes': file_sizes,
            'activity_combinations': activity_combinations,
            'benchmark_segments': segments,
            'qualitative_dataset_size': new_sizes.get('qualitative', '-'),
            'classification_benchmark_size': new_sizes.get('classification', '-'),
        }
        
        return render(request, 'download.html', context)


def statistics(request):
    # Top 10 Bioactivities 数据在服务端计算（基于更新后的 Benchbark 表 + 新的 bioactive 规则），
    # 结果缓存 1 小时，避免每次打开页面都重新聚合。缓存键带版本号，规则变更后可立即生效。
    cache_key = 'bioactivity_leaderboard_interval_v3'
    bioactivity_stats = cache.get(cache_key)
    if bioactivity_stats is None:
        try:
            bioactivity_stats = bioactivity_leaderboard()
        except Exception as exc:
            logger.warning('Unable to compute bioactivity leaderboard: %s', exc)
            bioactivity_stats = []
        cache.set(cache_key, bioactivity_stats, 3600)

    context = {
        'stStyle': "color:#09ffff !important;",
        'bioactivity_stats': bioactivity_stats,
        # 供模板内联到 JS；replace('<', ...) 防止值中断 <script> 块
        'bioactivity_stats_json': json.dumps(bioactivity_stats).replace('<', '\\u003C'),
    }
    return render(request, 'statistics.html', context)


def npchat(request):
    return render(request, 'npchat.html', {'npchatStyle': "color:#09ffff !important;"})


class StatisticsDataView(View):
    """
    Statistics 数据 AJAX API 端点
    返回 JSON 格式的统计数据供前端可视化
    """
    def get(self, request):
        try:
            from django.db import connection
            from django.db.models import Count
            
            # 1. Kingdom Distribution (Natural Products by Kingdom)
            kingdom_stats = []
            try:
                with connection.cursor() as cursor:
                    cursor.execute("""
                        SELECT 
                            o.Kingdom,
                            COUNT(DISTINCT ss.NP_Id) as count
                        FROM nps_species_source ss
                        JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id
                        WHERE o.Kingdom IS NOT NULL AND o.Kingdom != ''
                        GROUP BY o.Kingdom
                        ORDER BY count DESC
                    """)
                    columns = [col[0] for col in cursor.description]
                    kingdom_stats = [dict(zip(columns, row)) for row in cursor.fetchall()]
            except Exception as e:
                print(f"Error in kingdom_stats: {e}")
                kingdom_stats = []
            
            # 2. Molecular Weight Distribution
            mw_ranges = [
                (0, 200, "<200"),
                (200, 300, "200-300"),
                (300, 400, "300-400"),
                (400, 500, "400-500"),
                (500, 600, "500-600"),
                (600, 700, "600-700"),
                (700, 800, "700-800"),
                (800, 900, "800-900"),
                (900, 1000, "900-1000"),
                (1000, float('inf'), ">1000")
            ]
            
            mw_stats = []
            try:
                for min_mw, max_mw, label in mw_ranges:
                    if max_mw == float('inf'):
                        count = NpsPhysiChemProperties.objects.filter(
                            Molecular_Weight__gte=min_mw
                        ).count()
                    else:
                        count = NpsPhysiChemProperties.objects.filter(
                            Molecular_Weight__gte=min_mw,
                            Molecular_Weight__lt=max_mw
                        ).count()
                    
                    mw_stats.append({
                        'range': label,
                        'count': count
                    })
            except Exception as e:
                print(f"Error in mw_stats: {e}")
                mw_stats = []
            
            # 3. Target Type Distribution
            target_type_stats = {}
            try:
                with connection.cursor() as cursor:
                    # Cell Line
                    cursor.execute("SELECT COUNT(*) FROM nps_target_cellline")
                    target_type_stats['CELL-LINE'] = cursor.fetchone()[0]
                    
                    # Organism
                    cursor.execute("SELECT COUNT(*) FROM nps_target_organism")
                    target_type_stats['ORGANISM'] = cursor.fetchone()[0]
                    
                    # Protein
                    cursor.execute("SELECT COUNT(*) FROM nps_target_protein")
                    target_type_stats['PROTEIN'] = cursor.fetchone()[0]
                    
                    # Other
                    cursor.execute("SELECT COUNT(*) FROM nps_target_other")
                    target_type_stats['OTHER'] = cursor.fetchone()[0]
            except Exception as e:
                print(f"Error in target_type_stats: {e}")
                target_type_stats = {'CELL-LINE': 0, 'ORGANISM': 0, 'PROTEIN': 0, 'OTHER': 0}
            
            # 4. Organism Level Distribution
            organism_level_stats = []
            try:
                with connection.cursor() as cursor:
                    cursor.execute("""
                        SELECT 
                            Level,
                            COUNT(*) as count
                        FROM nps_organism
                        WHERE Level IS NOT NULL AND Level != ''
                        GROUP BY Level
                        ORDER BY count DESC
                    """)
                    columns = [col[0] for col in cursor.description]
                    organism_level_stats = [dict(zip(columns, row)) for row in cursor.fetchall()]
            except Exception as e:
                print(f"Error in organism_level_stats: {e}")
                organism_level_stats = []
            
            # 5. Top Bioactivities (基于更新后的 Benchbark 表与新的 bioactive 判定规则)
            bioactivity_stats = []
            try:
                bioactivity_stats = bioactivity_leaderboard()
            except Exception as e:
                print(f"Error in bioactivity_stats: {e}")
                bioactivity_stats = []
            
            # 6. Target Count per Natural Product Distribution (统计天然产物的靶点数量范围)
            compounds_per_target_stats = []
            try:
                with connection.cursor() as cursor:
                    # 从nps_physi_chem_properties表获取每个天然产物的靶点数量
                    cursor.execute("""
                        SELECT 
                            COALESCE(num_target, 0) as target_count
                        FROM nps_physi_chem_properties
                        WHERE num_target IS NOT NULL
                    """)
                    target_counts = [row[0] for row in cursor.fetchall()]
                
                target_count_ranges = [
                    (1, 1, "1"),
                    (2, 3, "2-3"),
                    (4, 6, "4-6"),
                    (7, 10, "7-10"),
                    (11, 20, "11-20"),
                    (21, 50, "21-50"),
                    (51, 100, "51-100"),
                    (101, float('inf'), ">100")
                ]
                
                for min_targets, max_targets, label in target_count_ranges:
                    if max_targets == float('inf'):
                        count = sum(1 for tc in target_counts if tc >= min_targets)
                    else:
                        count = sum(1 for tc in target_counts if min_targets <= tc <= max_targets)
                    
                    compounds_per_target_stats.append({
                        'range': label,
                        'count': count
                    })
            except Exception as e:
                print(f"Error in compounds_per_target_stats: {e}")
                compounds_per_target_stats = []
            
            # 7. Bioactivity Count per Natural Product Distribution (统计天然产物的活性数量范围)
            bioactivities_per_target_stats = []
            try:
                with connection.cursor() as cursor:
                    # 从nps_physi_chem_properties表获取每个天然产物的活性数量
                    cursor.execute("""
                        SELECT 
                            COALESCE(num_bioactivities, 0) as bioactivity_count
                        FROM nps_physi_chem_properties
                        WHERE num_bioactivities IS NOT NULL
                    """)
                    bioactivity_counts = [row[0] for row in cursor.fetchall()]
                
                bioactivity_count_ranges = [
                    (1, 1, "1"),
                    (2, 5, "2-5"),
                    (6, 10, "6-10"),
                    (11, 20, "11-20"),
                    (21, 50, "21-50"),
                    (51, 100, "51-100"),
                    (101, 200, "101-200"),
                    (201, float('inf'), ">200")
                ]
                
                for min_bioactivities, max_bioactivities, label in bioactivity_count_ranges:
                    if max_bioactivities == float('inf'):
                        count = sum(1 for bc in bioactivity_counts if bc >= min_bioactivities)
                    else:
                        count = sum(1 for bc in bioactivity_counts if min_bioactivities <= bc <= max_bioactivities)
                    
                    bioactivities_per_target_stats.append({
                        'range': label,
                        'count': count
                    })
            except Exception as e:
                print(f"Error in bioactivities_per_target_stats: {e}")
                bioactivities_per_target_stats = []
            
            # 8. Differential Gene Count Distribution
            differgene_count_stats = []
            try:
                with connection.cursor() as cursor:
                    # 获取所有differgene字段的数据，differgene字段现在是整数类型，表示差异基因数量
                    cursor.execute("""
                        SELECT 
                            Sig_Id,
                            differgene
                        FROM nps_geneexpression
                        WHERE differgene IS NOT NULL AND differgene > 0
                    """)
                    rows = cursor.fetchall()
                    
                    # 直接使用differgene的整数值作为差异基因数量
                    gene_counts = []
                    for sig_id, differgene in rows:
                        if differgene is not None:
                            try:
                                gene_count = int(differgene)
                                if gene_count > 0:
                                    gene_counts.append(gene_count)
                            except (ValueError, TypeError):
                                continue
                    
                    # 定义差异基因数量范围
                    gene_count_ranges = [
                        (1, 50, "1-50"),
                        (51, 100, "51-100"),
                        (101, 200, "101-200"),
                        (201, 300, "201-300"),
                        (301, 400, "301-400"),
                        (401, 500, "401-500"),
                        (501, 1000, "501-1000"),
                        (1001, float('inf'), ">1000")
                    ]
                    
                    for min_count, max_count, label in gene_count_ranges:
                        if max_count == float('inf'):
                            count = sum(1 for c in gene_counts if c >= min_count)
                        else:
                            count = sum(1 for c in gene_counts if min_count <= c <= max_count)
                        
                        differgene_count_stats.append({
                            'range': label,
                            'count': count
                        })
                    
            except Exception as e:
                print(f"Error in differgene_count_stats: {e}")
                differgene_count_stats = []
            
            # 9. Taxonomy Distribution (Kingdom -> Phylum -> Class)
            taxonomy_tree = []
            try:
                with connection.cursor() as cursor:
                    # 获取所有有效的 Kingdom, Phylum, Class 组合及其计数
                    cursor.execute("""
                        SELECT 
                            o.Kingdom,
                            o.Phylum,
                            o.Class,
                            COUNT(DISTINCT ss.NP_Id) as count
                        FROM nps_species_source ss
                        JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id
                        WHERE o.Kingdom IS NOT NULL AND o.Kingdom != ''
                            AND ss.NP_Id IS NOT NULL
                        GROUP BY o.Kingdom, o.Phylum, o.Class
                        ORDER BY o.Kingdom, o.Phylum, o.Class
                    """)
                    rows = cursor.fetchall()
                    
                    # 构建层次结构：Kingdom -> Phylum -> Class
                    kingdom_map = {}
                    phylum_map = {}  # 用于存储 (Kingdom, Phylum) -> children
                    
                    def is_unknown(value):
                        """Return True if the taxonomy value is missing or marked as Unknown."""
                        if value is None:
                            return True
                        normalized = str(value).strip()
                        return normalized == '' or normalized.lower() == 'unknown'
                    
                    for kingdom, phylum, class_name, count in rows:
                        # 跳过 Unknown 类型的数据
                        if is_unknown(kingdom) or is_unknown(phylum) or is_unknown(class_name):
                            continue
                        
                        # 处理 Kingdom 层级
                        if kingdom not in kingdom_map:
                            kingdom_map[kingdom] = {
                                'name': kingdom,
                                'children': [],
                                'total_count': 0
                            }
                        
                        # 处理 Phylum 层级
                        phylum_key = (kingdom, phylum)
                        if phylum_key not in phylum_map:
                            phylum_node = {
                                'name': phylum,
                                'children': [],
                                'total_count': 0
                            }
                            kingdom_map[kingdom]['children'].append(phylum_node)
                            phylum_map[phylum_key] = phylum_node
                        
                        # 处理 Class 层级
                        class_node = {
                            'name': class_name if class_name else 'Unknown',
                            'value': count
                        }
                        phylum_map[phylum_key]['children'].append(class_node)
                        phylum_map[phylum_key]['total_count'] += count
                        kingdom_map[kingdom]['total_count'] += count
                    
                    # 转换为 ECharts sunburst 需要的格式
                    # 生成颜色映射 - 使用植物主题配色方案（参考TCMPG Plant模块）
                    # 植物主题配色：以绿色系为主，辅以黄色、橙色、棕色等自然色
                    # 配色方案基于Material Design和自然植物色彩
                    plant_color_palette = [
                        # 浅绿色系（用于内层）
                        '#A5D6A7',  # Light Green 300
                        '#C8E6C9',  # Light Green 200
                        '#81C784',  # Light Green 400
                        '#AED581',  # Light Green 400
                        '#9CCC65',  # Light Green 500
                        # 中绿色系（主要色调）
                        '#8BC34A',  # Light Green 500
                        '#66BB6A',  # Medium Green
                        '#4CAF50',  # Green 500
                        '#7CB342',  # Light Green 600
                        '#689F38',  # Light Green 700
                        '#558B2F',  # Light Green 800
                        # 深绿色系（用于强调）
                        '#43A047',  # Green 600
                        '#388E3C',  # Green 700
                        '#2E7D32',  # Green 800
                        '#1B5E20',  # Green 900
                        # 黄绿色系
                        '#CDDC39',  # Lime 500
                        '#D4E157',  # Lime 400
                        '#AFB42B',  # Lime 700
                        '#9E9D24',  # Lime 800
                        '#827717',  # Lime 900
                        # 青绿色系
                        '#26A69A',  # Teal 400
                        '#00897B',  # Teal 600
                        '#00695C',  # Teal 700
                        '#004D40',  # Teal 900
                        # 黄色系（辅助色）
                        '#FDD835',  # Yellow 600
                        '#FBC02D',  # Yellow 700
                        '#F9A825',  # Yellow 800
                        # 橙色系（辅助色）
                        '#FFB74D',  # Orange 300
                        '#FF9800',  # Orange 500
                        '#FB8C00',  # Orange 600
                        # 棕色系（辅助色，代表土壤/树干）
                        '#A1887F',  # Brown 300
                        '#8D6E63',  # Brown 400
                        '#795548',  # Brown 500
                        '#6D4C41',  # Brown 600
                    ]
                    
                    import random
                    random.seed(42)  # 固定随机种子，确保颜色一致
                    
                    # 颜色索引，用于循环使用调色板
                    color_index = {}
                    
                    def get_plant_color(level, name, parent_name=None):
                        """根据层级和名称获取植物主题颜色"""
                        # 为每个层级创建颜色映射键
                        if level == 'kingdom':
                            key = f"kingdom_{name}"
                        elif level == 'phylum':
                            key = f"phylum_{parent_name}_{name}"
                        else:  # class
                            key = f"class_{parent_name}_{name}"
                        
                        if key not in color_index:
                            # 使用哈希值确保相同名称总是得到相同颜色
                            hash_val = hash(key) % len(plant_color_palette)
                            color_index[key] = hash_val
                        
                        idx = color_index[key]
                        return plant_color_palette[idx]
                    
                    taxonomy_tree = []
                    for kingdom, kingdom_data in kingdom_map.items():
                        kingdom_node = {
                            'name': kingdom,
                            'count': kingdom_data['total_count'],
                            'itemStyle': {
                                'color': get_plant_color('kingdom', kingdom)
                            },
                            'children': []
                        }
                        
                        # 处理 Phylum
                        for phylum_node in kingdom_data['children']:
                            phylum_item = {
                                'name': phylum_node['name'],
                                'count': phylum_node['total_count'],
                                'itemStyle': {
                                    'color': get_plant_color('phylum', phylum_node['name'], kingdom)
                                },
                                'children': []
                            }
                            
                            # 处理 Class
                            for class_node in phylum_node['children']:
                                class_item = {
                                    'name': class_node['name'],
                                    'value': 1,  # ensure equal width for each class
                                    'count': class_node['value'],
                                    'itemStyle': {
                                        'color': get_plant_color('class', class_node['name'], phylum_node['name'])
                                    }
                                }
                                phylum_item['children'].append(class_item)
                            
                            kingdom_node['children'].append(phylum_item)
                        
                        taxonomy_tree.append(kingdom_node)
                    
            except Exception as e:
                print(f"Error in taxonomy_tree: {e}")
                import traceback
                traceback.print_exc()
                taxonomy_tree = []
            
            return JsonResponse({
                'success': True,
                'data': {
                    'kingdom_stats': kingdom_stats,
                    'mw_stats': mw_stats,
                    'target_type_stats': target_type_stats,
                    'organism_level_stats': organism_level_stats,
                    'bioactivity_stats': bioactivity_stats,
                    'compounds_per_target_stats': compounds_per_target_stats,
                    'bioactivities_per_target_stats': bioactivities_per_target_stats,
                    'differgene_count_stats': differgene_count_stats,
                    'taxonomy_tree': taxonomy_tree,
                }
            })
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


def document(request):
    return render(request, 'statistics.html', {'doStyle': "color:#09ffff !important;"})

class NaturalProductsView(View):
    """
    Natural Products 页面视图 - 立即返回页面框架
    数据通过 AJAX API 异步加载
    """
    def get(self, request):
        # 立即返回页面框架，不查询数据
        context = {
            'brStyle': "color:#09ffff !important;",
            'title': 'Browse Natural Products',
            'page_obj': None,  # 空数据，前端会通过 AJAX 加载
            'filter_stats': {
                'kingdom_stats': [],
                'mw_stats': [],
                'total_count': 0
            },
            'current_filters': {
                'search': '',
                'kingdom': '',
                'mw_min': '',
                'mw_max': '',
                'bioactivity': '',
            }
        }
        
        return render(request, 'natural_products.html', context)


class NaturalProductsDataView(View):
    """
    Natural Products 数据 AJAX API 端点
    返回 JSON 格式的数据供前端异步加载
    """
    
    def _parse_filters_from_request(self, request):
        """
        解析请求中的过滤器参数，支持多个相同字段的过滤器值
        返回过滤器列表，每个过滤器包含字段名、类型、值和连接运算符
        
        前端发送格式：
        - filter_fields=molecular_formula,mw,molecular_formula (字段顺序)
        - molecular_formula=C1 (第一个过滤器)
        - mw_min=100&mw_max=200 (第二个过滤器)
        - molecular_formula_op=AND&molecular_formula=C2 (第三个过滤器，AND连接前一个)
        - molecular_formula_op=OR&molecular_formula=C3 (第四个过滤器，OR连接前一个)
        
        注意：_op参数在过滤器之前添加，连接当前过滤器与前一个过滤器
        """
        # Field mapping: frontend field name -> database field name
        field_mapping = {
            'search': None,  # Special handling
            'molecular_formula': 'Molecular_Formula',
            'smiles': 'canonical_smiles',
            'standard_inchi': 'Standard_InChI',
            'standard_inchi_key': 'Standard_InChI_Key',
            'iupac_name': 'Iupac_name',
            'synonyms': 'Synonyms',
            'mw': 'Molecular_Weight',
            'alogp': 'Alogp',
            'hbd': 'Hydrogen_Bond_Donor_Count',
            'hba': 'Hydrogen_Bond_Acceptor_Count',
            'rotatable': 'Rotatable_Bond_count',
            'tpsa': 'TopoPSA'
        }
        
        filters = []
        
        # Get field order from filter_fields parameter if provided
        # Support two formats:
        # 1. filter_fields=search,search (single string with commas)
        # 2. filter_fields=search&filter_fields=search (multiple parameters)
        filter_fields_param = request.GET.get('filter_fields', '')
        filter_fields_list = request.GET.getlist('filter_fields')
        
        if filter_fields_param:
            # Check if it's a comma-separated string
            if ',' in filter_fields_param:
                # Format 1: single string with commas
                field_order = [f.strip() for f in filter_fields_param.split(',') if f.strip()]
            else:
                # Format 2: multiple parameters, use getlist
                field_order = [f.strip() for f in filter_fields_list if f.strip()]
        elif filter_fields_list:
            # No single value, but have list
            field_order = [f.strip() for f in filter_fields_list if f.strip()]
        else:
            # Fallback: collect all fields that have values (no duplicates)
            field_order = []
            for field_name in field_mapping.keys():
                # Check if field has any values
                single_values = request.GET.getlist(field_name)
                min_values = request.GET.getlist(field_name + '_min')
                max_values = request.GET.getlist(field_name + '_max')
                if single_values or min_values or max_values:
                    if field_name not in field_order:
                        field_order.append(field_name)
        
        # Collect all _op parameters by field name
        # Each field can have multiple _op parameters (one for each filter after the first)
        all_op_params = {}
        for field_name in field_mapping.keys():
            op_values = request.GET.getlist(field_name + '_op')
            if op_values:
                all_op_params[field_name] = op_values
        
        # Process filters in the order specified by filter_fields
        # The key insight: _op parameters are added with the field name of the CURRENT filter,
        # but they connect the current filter to the PREVIOUS filter
        filter_index = 0
        field_value_index = {}  # Track how many values we've processed for each field
        
        for field_name in field_order:
            if field_name not in field_mapping:
                continue
            
            # Initialize index for this field if not exists
            if field_name not in field_value_index:
                field_value_index[field_name] = {'single': 0, 'range': 0}
            
            # Check for single value filters first
            single_values = request.GET.getlist(field_name)
            if field_value_index[field_name]['single'] < len(single_values):
                value = single_values[field_value_index[field_name]['single']]
                if value and value.strip():
                    # Get connection operator for this filter
                    # The _op parameter is stored with the current field name
                    # For filter at index i, if i > 0, there should be an _op parameter
                    op = 'AND'  # Default for first filter
                    if filter_index > 0:
                        # The _op for this filter is stored with the current field name
                        # Count how many times this field appeared before (excluding current)
                        # This tells us which _op in the list to use
                        if field_name in all_op_params:
                            op_list = all_op_params[field_name]
                            # Count previous occurrences of this field in field_order
                            occurrences_before = sum(1 for f in field_order[:filter_index] if f == field_name)
                            # For different fields (occurrences_before == 0), use the first _op (index 0)
                            # For same field multiple values (occurrences_before > 0), use (occurrences_before - 1) as index
                            if occurrences_before == 0:
                                # This is a different field, use the first _op parameter
                                if len(op_list) > 0:
                                    op = op_list[0]
                            else:
                                # This is the same field with multiple values
                                # The _op index is (occurrences_before - 1) because:
                                # - First occurrence of field has no _op (it's the first filter)
                                # - Second occurrence uses first _op (index 0)
                                # - Third occurrence uses second _op (index 1), etc.
                                op_idx = occurrences_before - 1
                                if op_idx < len(op_list):
                                    op = op_list[op_idx]
                                elif len(op_list) > 0:
                                    # Fallback: use the last available _op
                                    op = op_list[-1]
                    
                    filters.append({
                        'field_name': field_name,
                        'type': 'single',
                        'value': value.strip(),
                        'op': op,
                        'index': filter_index
                    })
                    field_value_index[field_name]['single'] += 1
                    filter_index += 1
                    continue
            
            # Check for range filters
            min_values = request.GET.getlist(field_name + '_min')
            max_values = request.GET.getlist(field_name + '_max')
            range_idx = field_value_index[field_name]['range']
            
            if range_idx < len(min_values) or range_idx < len(max_values):
                min_val = min_values[range_idx] if range_idx < len(min_values) else ''
                max_val = max_values[range_idx] if range_idx < len(max_values) else ''
                
                if (min_val and min_val.strip()) or (max_val and max_val.strip()):
                    # Get connection operator
                    op = 'AND'  # Default for first filter
                    if filter_index > 0:
                        if field_name in all_op_params:
                            op_list = all_op_params[field_name]
                            # Count previous occurrences of this field in field_order
                            occurrences_before = sum(1 for f in field_order[:filter_index] if f == field_name)
                            # For different fields (occurrences_before == 0), use the first _op (index 0)
                            # For same field multiple values (occurrences_before > 0), use (occurrences_before - 1) as index
                            if occurrences_before == 0:
                                # This is a different field, use the first _op parameter
                                if len(op_list) > 0:
                                    op = op_list[0]
                            else:
                                # This is the same field with multiple values
                                op_idx = occurrences_before - 1
                                if op_idx < len(op_list):
                                    op = op_list[op_idx]
                                elif len(op_list) > 0:
                                    op = op_list[-1]
                    
                    filters.append({
                        'field_name': field_name,
                        'type': 'range',
                        'min': min_val.strip() if min_val else '',
                        'max': max_val.strip() if max_val else '',
                        'op': op,
                        'index': filter_index
                    })
                    field_value_index[field_name]['range'] += 1
                    filter_index += 1
        
        return filters, field_mapping
    
    def _build_q_from_filters(self, filters, field_mapping):
        """
        从过滤器列表构建Q对象
        """
        if not filters:
            return None
        
        final_q = None
        
        for filter_info in filters:
            field_name = filter_info['field_name']
            filter_type = filter_info['type']
            op = filter_info.get('op', 'AND')
            q_filter = None
            
            if field_name == 'search':
                # Special handling for search - only search in NP_Name and NP_Id (exact match, case-insensitive)
                value = filter_info.get('value', '')
                if value:
                    q_filter = (Q(NP_Id__iexact=value) | Q(NP_Name__iexact=value))
            elif field_name in field_mapping:
                db_field = field_mapping[field_name]
                if filter_type == 'single':
                    value = filter_info.get('value', '')
                    if value and db_field:
                        q_filter = Q(**{f'{db_field}__icontains': value})
                elif filter_type == 'range':
                    min_val = filter_info.get('min', '')
                    max_val = filter_info.get('max', '')
                    if min_val or max_val:
                        range_q = Q()
                        if min_val and min_val.strip():
                            try:
                                range_q &= Q(**{f'{db_field}__gte': float(min_val)})
                            except (ValueError, TypeError):
                                pass
                        if max_val and max_val.strip():
                            try:
                                range_q &= Q(**{f'{db_field}__lte': float(max_val)})
                            except (ValueError, TypeError):
                                pass
                        if range_q.children:
                            q_filter = range_q
            
            if q_filter:
                if final_q is None:
                    # First filter
                    final_q = q_filter
                else:
                    # Combine with previous filter using the connection operator
                    if op == 'OR':
                        final_q = final_q | q_filter
                    elif op == 'NOT':
                        final_q = final_q & (~q_filter)
                    else:  # AND (default)
                        final_q = final_q & q_filter
        
        return final_q
    
    def _generate_cache_key(self, request):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = []
        for key in sorted(request.GET.keys()):
            # 对于多值参数，使用 getlist 获取所有值
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'natural_products_data:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        # 检查所有可能的过滤参数
        filter_params = [
            'search', 'kingdom', 'mw_min', 'mw_max', 'bioactivity', 'bioactive_bioactivity',
            'target_count_range', 'bioactivity_count_range', 'np_ids',
            'molecular_formula', 'smiles', 'standard_inchi', 'standard_inchi_key',
            'iupac_name', 'synonyms', 'alogp_min', 'alogp_max',
            'hbd_min', 'hbd_max', 'hba_min', 'hba_max',
            'rotatable_min', 'rotatable_max', 'tpsa_min', 'tpsa_max',
            'filter_order', 'filter_fields'
        ]
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        # 检查多值参数
        for key in request.GET.keys():
            if any(key.startswith(prefix) for prefix in ['molecular_formula', 'smiles', 'standard_inchi', 'standard_inchi_key', 'iupac_name', 'synonyms', 'mw', 'alogp', 'hbd', 'hba', 'rotatable', 'tpsa']):
                return True
        
        return False
    
    def get(self, request):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # Get filter parameters
            search_term = request.GET.get('search', '')
            kingdom_filter = request.GET.get('kingdom', '')
            mw_min = request.GET.get('mw_min', '')
            mw_max = request.GET.get('mw_max', '')
            bioactivity_filter = request.GET.get('bioactivity', '')
            target_count_range = request.GET.get('target_count_range', '').strip()
            bioactivity_count_range = request.GET.get('bioactivity_count_range', '').strip()
            # 结构相似搜索传入的 NP_Id 列表（逗号分隔）
            np_ids_param = request.GET.get('np_ids', '')
            page = request.GET.get('page', 1)
            per_page = request.GET.get('per_page', 20)
            
            # Get filter order JSON if provided (legacy format)
            filter_order_json = request.GET.get('filter_order', '')
            
            # Base queryset
            queryset = NpsPhysiChemProperties.objects.all()

            # 如果提供了 np_ids 参数，则优先按 NP_Id 列表进行过滤
            # 这样可以复用同一套 natural_products 页面和前端渲染逻辑
            if np_ids_param:
                raw_ids = [np_id.strip() for np_id in np_ids_param.split(',') if np_id.strip()]
                if raw_ids:
                    queryset = queryset.filter(NP_Id__in=raw_ids)
            
            # Try new format first (supporting multiple values per field)
            filters, field_mapping = self._parse_filters_from_request(request)
            
            # Build Q objects from filters if available
            if filters and not filter_order_json:
                final_q = self._build_q_from_filters(filters, field_mapping)
                if final_q is not None:
                    queryset = queryset.filter(final_q)
            
            # Build Q objects based on filter order and logic operators (legacy JSON format)
            elif filter_order_json:
                try:
                    filter_order_data = json.loads(filter_order_json)
                    final_q = None
                    last_operator = 'AND'  # Default operator for first filter
                    
                    for i, item in enumerate(filter_order_data):
                        if item.get('type') == 'symbol':
                            # Store the operator for the next filter
                            # This operator connects the previous filter with the next filter
                            last_operator = item.get('symbol', 'AND')
                        elif item.get('type') == 'filter':
                            field_name = item.get('field')
                            filter_type = item.get('filterType')
                            filter_operator = item.get('operator', 'AND')  # The operator selected for this filter
                            
                            # Build Q object for this filter
                            q_filter = None
                            
                            if field_name == 'search':
                                # Special handling for search - only search in NP_Name and NP_Id (exact match, case-insensitive)
                                value = item.get('value', '')
                                if value:
                                    q_filter = (Q(NP_Id__iexact=value) | Q(NP_Name__iexact=value))
                            elif field_name in field_mapping:
                                db_field = field_mapping[field_name]
                                if filter_type == 'single':
                                    value = item.get('value', '')
                                    if value and db_field:
                                        q_filter = Q(**{f'{db_field}__icontains': value})
                                elif filter_type == 'range':
                                    min_val = item.get('min', '')
                                    max_val = item.get('max', '')
                                    if min_val or max_val:
                                        range_q = Q()
                                        if min_val:
                                            try:
                                                range_q &= Q(**{f'{db_field}__gte': float(min_val)})
                                            except (ValueError, TypeError):
                                                pass
                                        if max_val:
                                            try:
                                                range_q &= Q(**{f'{db_field}__lte': float(max_val)})
                                            except (ValueError, TypeError):
                                                pass
                                        if range_q.children:
                                            q_filter = range_q
                            
                            if q_filter:
                                # Combine with previous Q object based on last_operator
                                # last_operator is the symbol that appears before this filter
                                # The symbol determines how this filter connects to the previous one
                                # 
                                # Logic:
                                # - ADD AND: filter1 AND filter2 (both must be satisfied)
                                # - ADD OR: filter1 OR filter2 (at least one must be satisfied)
                                # - ADD NOT: filter1 AND NOT filter2 (filter2 is negated)
                                
                                if final_q is None:
                                    # First filter
                                    # If the first filter uses NOT operator, negate it
                                    if filter_operator == 'NOT':
                                        q_filter = ~q_filter
                                    final_q = q_filter
                                else:
                                    # Combine with previous filter using the operator from the symbol
                                    if last_operator == 'OR':
                                        # OR: previous_filter OR current_filter
                                        # At least one condition must be satisfied
                                        final_q = final_q | q_filter
                                    elif last_operator == 'NOT':
                                        # NOT: previous_filter AND NOT current_filter
                                        # The current filter is negated
                                        final_q = final_q & (~q_filter)
                                    else:  # AND (default)
                                        # AND: previous_filter AND current_filter
                                        # Both conditions must be satisfied
                                        final_q = final_q & q_filter
                                
                                # Reset last_operator for next iteration (default to AND)
                                last_operator = 'AND'
                    
                    # Apply the final Q object to queryset
                    if final_q is not None:
                        queryset = queryset.filter(final_q)
                except (json.JSONDecodeError, KeyError, ValueError) as e:
                    # Fall back to old method if JSON parsing fails
                    import traceback
                    traceback.print_exc()
                    pass
            
            # Fallback: Apply filters using old method if filter_order is not provided and no new filters
            if not filter_order_json and not filters:
                # Apply search filter first if provided - only search in NP_Name and NP_Id (exact match, case-insensitive)
                if search_term:
                    queryset = queryset.filter(
                        Q(NP_Id__iexact=search_term) | Q(NP_Name__iexact=search_term)
                    )
                
                # Apply other filters using old method
                # Get individual filter parameters with logic operators
                molecular_formula = request.GET.get('molecular_formula', '')
                molecular_formula_logic = request.GET.get('molecular_formula_logic', 'AND')
                smiles = request.GET.get('smiles', '')
                smiles_logic = request.GET.get('smiles_logic', 'AND')
                
                # Apply molecular formula filter
                if molecular_formula:
                    q_mf = Q(Molecular_Formula__icontains=molecular_formula)
                    if molecular_formula_logic == 'NOT':
                        q_mf = ~q_mf
                    queryset = queryset.filter(q_mf)
                
                # Apply SMILES filter
                if smiles:
                    q_smiles = Q(canonical_smiles__icontains=smiles)
                    if smiles_logic == 'NOT':
                        q_smiles = ~q_smiles
                    queryset = queryset.filter(q_smiles)
                
                # Apply range filters
                range_filters = {
                    'mw': ('Molecular_Weight', mw_min, mw_max, request.GET.get('mw_logic', 'AND')),
                    'alogp': ('Alogp', request.GET.get('alogp_min', ''), request.GET.get('alogp_max', ''), request.GET.get('alogp_logic', 'AND')),
                    'hbd': ('Hydrogen_Bond_Donor_Count', request.GET.get('hbd_min', ''), request.GET.get('hbd_max', ''), request.GET.get('hbd_logic', 'AND')),
                    'hba': ('Hydrogen_Bond_Acceptor_Count', request.GET.get('hba_min', ''), request.GET.get('hba_max', ''), request.GET.get('hba_logic', 'AND')),
                    'rotatable': ('Rotatable_Bond_count', request.GET.get('rotatable_min', ''), request.GET.get('rotatable_max', ''), request.GET.get('rotatable_logic', 'AND')),
                    'tpsa': ('TopoPSA', request.GET.get('tpsa_min', ''), request.GET.get('tpsa_max', ''), request.GET.get('tpsa_logic', 'AND'))
                }
                
                for field_key, (db_field, min_val, max_val, logic) in range_filters.items():
                    if min_val or max_val:
                        range_q = Q()
                        if min_val:
                            try:
                                range_q &= Q(**{f'{db_field}__gte': float(min_val)})
                            except (ValueError, TypeError):
                                pass
                        if max_val:
                            try:
                                range_q &= Q(**{f'{db_field}__lte': float(max_val)})
                            except (ValueError, TypeError):
                                pass
                        if range_q.children:
                            if logic == 'NOT':
                                range_q = ~range_q
                            queryset = queryset.filter(range_q)
            
            # Apply kingdom filter (always applied, not part of logic chain)
            if kingdom_filter:
                # Support multiple kingdoms (comma-separated); "Others" expands to merged kingdoms
                kingdoms = expand_kingdom_filter_values(
                    [k.strip() for k in kingdom_filter.split(',') if k.strip()]
                )
                
                # Get NP_Ids that match any of the kingdom filters using raw SQL join
                from django.db import connection
                with connection.cursor() as cursor:
                    # Build placeholders for IN clause
                    placeholders = ','.join(['%s'] * len(kingdoms))
                    query = f"""
                        SELECT DISTINCT ss.NP_Id 
                        FROM nps_species_source ss 
                        INNER JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id 
                        WHERE o.Kingdom IN ({placeholders})
                    """
                    cursor.execute(query, kingdoms)
                    kingdom_np_ids = [row[0] for row in cursor.fetchall()]
                queryset = queryset.filter(NP_Id__in=kingdom_np_ids)
            
            # Apply bioactivity filter (always applied, not part of logic chain)
            if bioactivity_filter:
                # Get NP_Ids that match the bioactivity filter from nps_bioactivity_num table
                variants = bioactivity_name_variants(bioactivity_filter)
                placeholders = ','.join(['%s'] * len(variants))
                from django.db import connection
                with connection.cursor() as cursor:
                    cursor.execute(f"""
                        SELECT DISTINCT NP_Id 
                        FROM nps_bioactivity_num 
                        WHERE Bioactivity IN ({placeholders}) AND NP_Id IS NOT NULL
                    """, variants)
                    bioactivity_np_ids = [row[0] for row in cursor.fetchall()]
                queryset = queryset.filter(NP_Id__in=bioactivity_np_ids)
            
            # Apply "bioactive" filter (Top 10 Bioactivities -> Bioactive Natural Products)
            # Bioactive = benchmark rows whose value interval lies entirely ≤ 10 μM, or entirely
            # > 50 % (Lower_open = 1 with Lower = 50 counts as > 50 %), or whose ActivityIds
            # starts with "Bio", on at least one target under that bioactivity type.
            bioactive_bioactivity = request.GET.get('bioactive_bioactivity', '').strip()
            if bioactive_bioactivity:
                from NPBioAct.services.benchmark_segments import (
                    bioactive_np_ids, InvalidBenchmarkSelection,
                )
                try:
                    bioactive_ids = bioactive_np_ids(bioactive_bioactivity)
                except InvalidBenchmarkSelection:
                    bioactive_ids = []
                queryset = queryset.filter(NP_Id__in=bioactive_ids)
            
            # Apply target count range filter
            if target_count_range:
                def parse_target_count_range(range_str):
                    """解析靶点数量范围字符串，返回(min, max)"""
                    if not range_str:
                        return None, None
                    
                    if range_str.startswith('>'):
                        # >100
                        min_count = int(range_str[1:])
                        return min_count, float('inf')
                    elif '-' in range_str:
                        # 1, 2-3, 4-6等
                        parts = range_str.split('-')
                        if len(parts) == 2:
                            try:
                                min_count = int(parts[0])
                                max_count = int(parts[1])
                                return min_count, max_count
                            except ValueError:
                                return None, None
                        else:
                            # 单个数字，如"1"
                            try:
                                num = int(range_str)
                                return num, num
                            except ValueError:
                                return None, None
                    else:
                        # 单个数字，如"1"
                        try:
                            num = int(range_str)
                            return num, num
                        except ValueError:
                            return None, None
                
                min_targets, max_targets = parse_target_count_range(target_count_range)
                if min_targets is not None:
                    if max_targets == float('inf'):
                        queryset = queryset.filter(num_target__gte=min_targets)
                    else:
                        queryset = queryset.filter(num_target__gte=min_targets, num_target__lte=max_targets)
            
            # Apply bioactivity count range filter
            if bioactivity_count_range:
                def parse_bioactivity_count_range(range_str):
                    """解析活性数量范围字符串，返回(min, max)"""
                    if not range_str:
                        return None, None
                    
                    if range_str.startswith('>'):
                        # >200
                        min_count = int(range_str[1:])
                        return min_count, float('inf')
                    elif '-' in range_str:
                        # 1, 2-5, 6-10等
                        parts = range_str.split('-')
                        if len(parts) == 2:
                            try:
                                min_count = int(parts[0])
                                max_count = int(parts[1])
                                return min_count, max_count
                            except ValueError:
                                return None, None
                        else:
                            # 单个数字，如"1"
                            try:
                                num = int(range_str)
                                return num, num
                            except ValueError:
                                return None, None
                    else:
                        # 单个数字，如"1"
                        try:
                            num = int(range_str)
                            return num, num
                        except ValueError:
                            return None, None
                
                min_bioactivities, max_bioactivities = parse_bioactivity_count_range(bioactivity_count_range)
                if min_bioactivities is not None:
                    if max_bioactivities == float('inf'):
                        queryset = queryset.filter(num_bioactivities__gte=min_bioactivities)
                    else:
                        queryset = queryset.filter(num_bioactivities__gte=min_bioactivities, num_bioactivities__lte=max_bioactivities)
            
            # Get total count before applying values() for better performance
            # count() doesn't need field values, so it's more efficient to call it first
            total_count = queryset.count()
            
            # Limit the selected fields to reduce query payload and model instantiation
            # Only fetch the three fields needed by the frontend: NP_Id, NP_Name, Molecular_Weight
            queryset = queryset.values('NP_Id', 'NP_Name', 'Molecular_Weight')
            
            # Add default ordering to avoid pagination inconsistencies
            if not queryset.query.order_by:
                queryset = queryset.order_by('NP_Id')
            
            # Pagination
            try:
                per_page = int(per_page)
            except ValueError:
                per_page = 20
                
            paginator = Paginator(queryset, per_page)
            page_obj = paginator.get_page(page)
            
            # Prepare data list
            data_list = []
            for np in page_obj:
                mw_value = np.get('Molecular_Weight')
                data_list.append({
                    'NP_Id': np.get('NP_Id') or '-',
                    'NP_Name': np.get('NP_Name') or '-',
                    'Molecular_Weight': float(mw_value) if mw_value else None,
                })
            
            # Prepare response data
            response_data = {
                'data': data_list,
                'total': total_count,
                'page': page_obj.number,
                'total_pages': paginator.num_pages,
                'per_page': per_page,
            }
            
            # Determine cache timeout based on whether filters are applied
            # 优化缓存策略：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # Store response in cache
            cache.set(cache_key, response_data, cache_timeout)
            
            # Return JSON response
            return JsonResponse(response_data)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'error': str(e),
                'data': [],
                'total': 0
            }, status=500)
    
    def get_filter_stats(self, queryset=None):
        """Get statistics for filters based on the provided queryset"""
        # If no queryset provided, use all natural products
        if queryset is None:
            queryset = NpsPhysiChemProperties.objects.all()

        # Ensure there is no unnecessary ordering in the subqueries
        queryset = queryset.order_by()

        # Get total count from the queryset
        total_count = queryset.count()

        if total_count == 0:
            return {
                'kingdom_stats': [],
                'mw_stats': [],
                'total_count': 0
            }
        
        # Prepare subquery for filtered NP IDs
        np_ids_subquery = queryset.values('NP_Id').order_by()

        # Taxonomy (Kingdom) statistics - use ORM aggregations to avoid transferring large ID lists
        kingdom_stats = []
        
        # Get distinct NP_Id and Kingdom pairs first, then count by kingdom
        # This ensures each natural product is counted once per kingdom, even if it has multiple species sources
        kingdom_counts = (
            NpsSpeciesSource.objects
            .filter(NP_Id__in=Subquery(np_ids_subquery))
            .exclude(NP_Id__isnull=True)
            .annotate(
                kingdom=Subquery(
                    NpsOrganism.objects
                    .filter(Organism_Id=OuterRef('Organism_Id'))
                    .values('Kingdom')[:1]
                )
            )
            .exclude(kingdom__isnull=True)
            .exclude(kingdom__exact='')
            .values('NP_Id', 'kingdom')
            .distinct()  # Get distinct (NP_Id, kingdom) pairs first
            .values('kingdom')  # Then group by kingdom
            .annotate(count=Count('NP_Id', distinct=True))  # Count distinct NP_Ids per kingdom
            .order_by('-count')
        )

        for item in kingdom_counts:
            count = item['count']
            percentage = (count / total_count * 100) if total_count > 0 else 0
            kingdom_stats.append({
                'Kingdom': item['kingdom'],
                'count': count,
                'percentage': round(percentage, 3)
            })

        kingdom_stats = aggregate_kingdom_stats_for_natural_products(kingdom_stats, total_count)
        
        # Molecular weight ranges - calculate based on filtered queryset in a single query
        mw_ranges = [
            (0, 100, "[0 to 100)"),
            (100, 200, "[100 to 200)"),
            (200, 300, "[200 to 300)"),
            (300, 400, "[300 to 400)"),
            (400, 500, "[400 to 500)"),
            (500, 600, "[500 to 600)"),
            (600, 700, "[600 to 700)"),
            (700, 800, "[700 to 800)"),
            (800, 900, "[800 to 900)"),
            (900, 1000, "[900 to 1000)"),
            (1000, float('inf'), "[1000 to ∞)")
        ]
        
        mw_bucket_cases = []
        for idx, (min_mw, max_mw, _) in enumerate(mw_ranges):
            if max_mw == float('inf'):
                condition = Q(Molecular_Weight__gte=min_mw)
            else:
                condition = Q(Molecular_Weight__gte=min_mw, Molecular_Weight__lt=max_mw)
            mw_bucket_cases.append(When(condition, then=Value(idx)))

        mw_bucket_counts = (
            queryset.annotate(
                mw_bucket=Case(
                    *mw_bucket_cases,
                    default=Value(None),
                    output_field=IntegerField(),
                )
            )
            .values('mw_bucket')
            .annotate(count=Count('NP_Id'))
            .filter(mw_bucket__isnull=False)
        )

        bucket_count_map = {item['mw_bucket']: item['count'] for item in mw_bucket_counts}

        mw_stats = []
        for idx, (_, _, label) in enumerate(mw_ranges):
            count = bucket_count_map.get(idx, 0)
            percentage = (count / total_count * 100) if total_count > 0 else 0
            mw_stats.append({
                'range': label,
                'count': count,
                'percentage': round(percentage, 3)
            })
        
        return {
            'kingdom_stats': kingdom_stats,
            'mw_stats': mw_stats,
            'total_count': total_count
        }


class NaturalProductsFiltersView(View):
    """
    Natural Products 筛选器数据 AJAX API 端点
    返回 JSON 格式的筛选器统计信息
    """
    def _generate_cache_key(self, request):
        """
        生成基于所有查询参数的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = []
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'natural_products_filters:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        # 检查所有可能的过滤参数
        filter_params = [
            'search', 'kingdom', 'mw_min', 'mw_max', 'bioactivity', 'bioactive_bioactivity',
            'target_count_range', 'bioactivity_count_range', 'np_ids',
            'molecular_formula', 'smiles', 'standard_inchi', 'standard_inchi_key',
            'iupac_name', 'synonyms', 'alogp_min', 'alogp_max',
            'hbd_min', 'hbd_max', 'hba_min', 'hba_max',
            'rotatable_min', 'rotatable_max', 'tpsa_min', 'tpsa_max',
            'filter_order', 'filter_fields'
        ]
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        # 检查多值参数（如 molecular_formula_op, mw_min 等）
        for key in request.GET.keys():
            if any(key.startswith(prefix) for prefix in ['molecular_formula', 'smiles', 'standard_inchi', 'standard_inchi_key', 'iupac_name', 'synonyms', 'mw', 'alogp', 'hbd', 'hba', 'rotatable', 'tpsa']):
                return True
        
        return False
    
    def get(self, request):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 使用 NaturalProductsDataView 的 get_filter_stats 方法
            data_view = NaturalProductsDataView()
            
            # 重用 NaturalProductsDataView 的过滤逻辑来构建 queryset
            # 创建一个临时的 NaturalProductsDataView 实例来应用所有过滤条件
            queryset = self._apply_filters(request)
            
            filter_stats = data_view.get_filter_stats(queryset)
            
            # 优化缓存策略：无过滤条件缓存更长时间（24小时），有过滤条件缓存1小时
            # 这样可以提高无筛选时的加载速度，同时保持筛选结果的相对新鲜
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, filter_stats, cache_timeout)
            
            return JsonResponse(filter_stats)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'error': str(e),
                'kingdom_stats': [],
                'mw_stats': [],
                'total_count': 0
            }, status=500)
    
    def _apply_filters(self, request):
        """
        应用所有过滤条件，重用 NaturalProductsDataView 的过滤逻辑
        """
        # Get filter parameters
        np_ids_param = request.GET.get('np_ids', '')
        kingdom_filter = request.GET.get('kingdom', '')
        bioactivity_filter = request.GET.get('bioactivity', '')
        bioactive_bioactivity = request.GET.get('bioactive_bioactivity', '').strip()
        target_count_range = request.GET.get('target_count_range', '').strip()
        bioactivity_count_range = request.GET.get('bioactivity_count_range', '').strip()
        
        # Get filter order JSON if provided (legacy format)
        filter_order_json = request.GET.get('filter_order', '')
        
        # Base queryset
        queryset = NpsPhysiChemProperties.objects.all()

        # 如果提供了 np_ids 参数，则优先按 NP_Id 列表进行过滤
        # 与 NaturalProductsDataView.get 中的逻辑保持一致，这样
        # Filter Options（kingdom 与 MW 统计）就只基于相似化合物子集计算
        if np_ids_param:
            raw_ids = [np_id.strip() for np_id in np_ids_param.split(',') if np_id.strip()]
            if raw_ids:
                queryset = queryset.filter(NP_Id__in=raw_ids)
        
        # Reuse NaturalProductsDataView's parsing logic
        data_view = NaturalProductsDataView()
        filters, field_mapping = data_view._parse_filters_from_request(request)
        
        # Build Q objects from filters if available
        if filters and not filter_order_json:
            final_q = data_view._build_q_from_filters(filters, field_mapping)
            if final_q is not None:
                queryset = queryset.filter(final_q)
        
        # Build Q objects based on filter order and logic operators (legacy JSON format)
        elif filter_order_json:
            try:
                filter_order_data = json.loads(filter_order_json)
                final_q = None
                last_operator = 'AND'  # Default operator for first filter
                
                for i, item in enumerate(filter_order_data):
                    if item.get('type') == 'symbol':
                        # Store the operator for the next filter
                        last_operator = item.get('symbol', 'AND')
                    elif item.get('type') == 'filter':
                        field_name = item.get('field')
                        filter_type = item.get('filterType')
                        filter_operator = item.get('operator', 'AND')
                        
                        # Build Q object for this filter
                        q_filter = None
                        
                        if field_name == 'search':
                            # Special handling for search - search in multiple fields
                            value = item.get('value', '')
                            if value:
                                q_filter = (Q(NP_Id__icontains=value) | 
                                          Q(NP_Name__icontains=value) |
                                          Q(Standard_InChI_Key__icontains=value) |
                                          Q(Standard_InChI__icontains=value) |
                                          Q(Iupac_name__icontains=value) |
                                          Q(Synonyms__icontains=value))
                        elif field_name in field_mapping:
                            db_field = field_mapping[field_name]
                            if filter_type == 'single':
                                value = item.get('value', '')
                                if value and db_field:
                                    q_filter = Q(**{f'{db_field}__icontains': value})
                            elif filter_type == 'range':
                                min_val = item.get('min', '')
                                max_val = item.get('max', '')
                                if min_val or max_val:
                                    range_q = Q()
                                    if min_val:
                                        try:
                                            range_q &= Q(**{f'{db_field}__gte': float(min_val)})
                                        except (ValueError, TypeError):
                                            pass
                                    if max_val:
                                        try:
                                            range_q &= Q(**{f'{db_field}__lte': float(max_val)})
                                        except (ValueError, TypeError):
                                            pass
                                    if range_q.children:
                                        q_filter = range_q
                        
                        if q_filter:
                            if final_q is None:
                                # First filter
                                if filter_operator == 'NOT':
                                    q_filter = ~q_filter
                                final_q = q_filter
                            else:
                                # Combine with previous filter using the operator from the symbol
                                if last_operator == 'OR':
                                    final_q = final_q | q_filter
                                elif last_operator == 'NOT':
                                    final_q = final_q & (~q_filter)
                                else:  # AND (default)
                                    final_q = final_q & q_filter
                            
                            # Reset last_operator for next iteration
                            last_operator = 'AND'
                
                # Apply the final Q object to queryset
                if final_q is not None:
                    queryset = queryset.filter(final_q)
            except (json.JSONDecodeError, KeyError, ValueError) as e:
                # Fall back to old method if JSON parsing fails
                import traceback
                traceback.print_exc()
                pass
        
        # Fallback: Apply filters using old method if filter_order is not provided and no new filters
        if not filter_order_json and not filters:
            # Apply search filter first if provided - only search in NP_Name and NP_Id (exact match, case-insensitive)
            search_term = request.GET.get('search', '')
            if search_term:
                queryset = queryset.filter(
                    Q(NP_Id__iexact=search_term) | Q(NP_Name__iexact=search_term)
                )
            
            # Apply other filters using old method
            # Get individual filter parameters with logic operators
            molecular_formula = request.GET.get('molecular_formula', '')
            molecular_formula_logic = request.GET.get('molecular_formula_logic', 'AND')
            smiles = request.GET.get('smiles', '')
            smiles_logic = request.GET.get('smiles_logic', 'AND')
            
            # Apply molecular formula filter
            if molecular_formula:
                q_mf = Q(Molecular_Formula__icontains=molecular_formula)
                if molecular_formula_logic == 'NOT':
                    q_mf = ~q_mf
                queryset = queryset.filter(q_mf)
            
            # Apply SMILES filter
            if smiles:
                q_smiles = Q(canonical_smiles__icontains=smiles)
                if smiles_logic == 'NOT':
                    q_smiles = ~q_smiles
                queryset = queryset.filter(q_smiles)
            
            # Apply range filters
            mw_min = request.GET.get('mw_min', '')
            mw_max = request.GET.get('mw_max', '')
            range_filters = {
                'mw': ('Molecular_Weight', mw_min, mw_max, request.GET.get('mw_logic', 'AND')),
                'alogp': ('Alogp', request.GET.get('alogp_min', ''), request.GET.get('alogp_max', ''), request.GET.get('alogp_logic', 'AND')),
                'hbd': ('Hydrogen_Bond_Donor_Count', request.GET.get('hbd_min', ''), request.GET.get('hbd_max', ''), request.GET.get('hbd_logic', 'AND')),
                'hba': ('Hydrogen_Bond_Acceptor_Count', request.GET.get('hba_min', ''), request.GET.get('hba_max', ''), request.GET.get('hba_logic', 'AND')),
                'rotatable': ('Rotatable_Bond_count', request.GET.get('rotatable_min', ''), request.GET.get('rotatable_max', ''), request.GET.get('rotatable_logic', 'AND')),
                'tpsa': ('TopoPSA', request.GET.get('tpsa_min', ''), request.GET.get('tpsa_max', ''), request.GET.get('tpsa_logic', 'AND'))
            }
            
            for field_key, (db_field, min_val, max_val, logic) in range_filters.items():
                if min_val or max_val:
                    range_q = Q()
                    if min_val:
                        try:
                            range_q &= Q(**{f'{db_field}__gte': float(min_val)})
                        except (ValueError, TypeError):
                            pass
                    if max_val:
                        try:
                            range_q &= Q(**{f'{db_field}__lte': float(max_val)})
                        except (ValueError, TypeError):
                            pass
                    if range_q.children:
                        if logic == 'NOT':
                            range_q = ~range_q
                        queryset = queryset.filter(range_q)
        
        # Apply kingdom filter (always applied, not part of logic chain)
        if kingdom_filter:
            kingdoms = expand_kingdom_filter_values(
                [k.strip() for k in kingdom_filter.split(',') if k.strip()]
            )
            
            # Get NP_Ids that match any of the kingdom filters using raw SQL join
            from django.db import connection
            with connection.cursor() as cursor:
                # Build placeholders for IN clause
                placeholders = ','.join(['%s'] * len(kingdoms))
                query = f"""
                    SELECT DISTINCT ss.NP_Id 
                    FROM nps_species_source ss 
                    INNER JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id 
                    WHERE o.Kingdom IN ({placeholders})
                """
                cursor.execute(query, kingdoms)
                kingdom_np_ids = [row[0] for row in cursor.fetchall()]
            queryset = queryset.filter(NP_Id__in=kingdom_np_ids)
        
        # Apply bioactivity filter (always applied, not part of logic chain)
        if bioactivity_filter:
            # Get NP_Ids that match the bioactivity filter from nps_bioactivity_num table
            variants = bioactivity_name_variants(bioactivity_filter)
            placeholders = ','.join(['%s'] * len(variants))
            from django.db import connection
            with connection.cursor() as cursor:
                cursor.execute(f"""
                    SELECT DISTINCT NP_Id 
                    FROM nps_bioactivity_num 
                    WHERE Bioactivity IN ({placeholders}) AND NP_Id IS NOT NULL
                """, variants)
                bioactivity_np_ids = [row[0] for row in cursor.fetchall()]
            queryset = queryset.filter(NP_Id__in=bioactivity_np_ids)
        
        # Apply "bioactive" filter (Top 10 Bioactivities -> Bioactive Natural Products)
        # Keep this in sync with NaturalProductsDataView so the sidebar statistics
        # reflect the same subset as the results list.
        if bioactive_bioactivity:
            from NPBioAct.services.benchmark_segments import (
                bioactive_np_ids, InvalidBenchmarkSelection,
            )
            try:
                bioactive_ids = bioactive_np_ids(bioactive_bioactivity)
            except InvalidBenchmarkSelection:
                bioactive_ids = []
            queryset = queryset.filter(NP_Id__in=bioactive_ids)
        
        # Apply target count range filter
        if target_count_range:
            def parse_target_count_range(range_str):
                """解析靶点数量范围字符串，返回(min, max)"""
                if not range_str:
                    return None, None
                
                if range_str.startswith('>'):
                    # >100
                    min_count = int(range_str[1:])
                    return min_count, float('inf')
                elif '-' in range_str:
                    # 1, 2-3, 4-6等
                    parts = range_str.split('-')
                    if len(parts) == 2:
                        try:
                            min_count = int(parts[0])
                            max_count = int(parts[1])
                            return min_count, max_count
                        except ValueError:
                            return None, None
                    else:
                        # 单个数字，如"1"
                        try:
                            num = int(range_str)
                            return num, num
                        except ValueError:
                            return None, None
                else:
                    # 单个数字，如"1"
                    try:
                        num = int(range_str)
                        return num, num
                    except ValueError:
                        return None, None
            
            min_targets, max_targets = parse_target_count_range(target_count_range)
            if min_targets is not None:
                if max_targets == float('inf'):
                    queryset = queryset.filter(num_target__gte=min_targets)
                else:
                    queryset = queryset.filter(num_target__gte=min_targets, num_target__lte=max_targets)
        
        # Apply bioactivity count range filter
        if bioactivity_count_range:
            def parse_bioactivity_count_range(range_str):
                """解析活性数量范围字符串，返回(min, max)"""
                if not range_str:
                    return None, None
                
                if range_str.startswith('>'):
                    # >200
                    min_count = int(range_str[1:])
                    return min_count, float('inf')
                elif '-' in range_str:
                    # 1, 2-5, 6-10等
                    parts = range_str.split('-')
                    if len(parts) == 2:
                        try:
                            min_count = int(parts[0])
                            max_count = int(parts[1])
                            return min_count, max_count
                        except ValueError:
                            return None, None
                    else:
                        # 单个数字，如"1"
                        try:
                            num = int(range_str)
                            return num, num
                        except ValueError:
                            return None, None
                else:
                    # 单个数字，如"1"
                    try:
                        num = int(range_str)
                        return num, num
                    except ValueError:
                        return None, None
            
            min_bioactivities, max_bioactivities = parse_bioactivity_count_range(bioactivity_count_range)
            if min_bioactivities is not None:
                if max_bioactivities == float('inf'):
                    queryset = queryset.filter(num_bioactivities__gte=min_bioactivities)
                else:
                    queryset = queryset.filter(num_bioactivities__gte=min_bioactivities, num_bioactivities__lte=max_bioactivities)
        
        return queryset


class OrganismView(View):
    """
    Organism 页面视图 - 立即返回页面框架
    数据通过 AJAX API 异步加载
    """
    def get(self, request):
        # 立即返回页面框架，不查询数据
        context = {
            'brStyle': "color:#09ffff !important;",
            'title': 'Browse Organisms',
        }
        return render(request, 'organism.html', context)
    
    def get_filter_stats(self, organisms=None):
        """
        Get statistics for organism filters based on the provided organisms list
        优化：如果已提供 organisms 列表，直接使用，避免重复查询数据库
        """
        from django.db import connection
        
        # If no organisms list provided, get all organisms - 只查询必要字段
        if organisms is None:
            with connection.cursor() as cursor:
                cursor.execute("""
                    SELECT 
                        o.Organism_Id,
                        o.Level,
                        COALESCE(o.Np_count, 0) as compound_count
                    FROM nps_organism o
                """)
                columns = [col[0] for col in cursor.description]
                organisms = [dict(zip(columns, row)) for row in cursor.fetchall()]
        
        total_count = len(organisms)
        
        # Level statistics - calculate from the organisms list
        level_counts = {}
        for org in organisms:
            level = org.get('Level')
            if level and level != '':
                level_counts[level] = level_counts.get(level, 0) + 1
        
        level_stats = [{'Level': level, 'count': count} 
                      for level, count in sorted(level_counts.items(), 
                                                 key=lambda x: x[1], reverse=True)]
        
        # NP count ranges - calculate from the organisms list
        compound_ranges = [
            (1, 1, "1"),
            (2, 3, "[2 to 3]"),
            (4, 6, "[4 to 6]"),
            (7, 10, "[7 to 10]"),
            (11, 50, "[11 to 50]"),
            (51, 200, "[51 to 200]"),
            (201, float('inf'), "[201 to ∞)")
        ]
        
        compound_stats = []
        
        for min_compounds, max_compounds, label in compound_ranges:
            if max_compounds == float('inf'):
                count = sum(1 for org in organisms 
                           if org.get('compound_count', 0) >= min_compounds)
            else:
                count = sum(1 for org in organisms 
                           if min_compounds <= org.get('compound_count', 0) <= max_compounds)
            
            percentage = (count / total_count * 100) if total_count > 0 else 0
            compound_stats.append({
                'range': label,
                'count': count,
                'percentage': round(percentage, 3)
            })
        
        return {
            'level_stats': level_stats,
            'compound_stats': compound_stats,
            'total_count': total_count
        }


class OrganismDataView(View):
    """
    Organism 数据 AJAX API 端点
    返回分页的 organism 数据作为 JSON
    优化：只返回必要字段以提高性能，支持服务端分页
    """
    def _generate_cache_key(self, request, for_filter_stats=False):
        """
        生成基于查询参数的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = []
        for key in sorted(request.GET.keys()):
            # 对于filter_stats，只需要过滤相关的参数，不需要分页和排序参数
            if for_filter_stats:
                # filter_stats只需要搜索和过滤参数
                if key not in ['page', 'per_page', 'sort_column', 'sort_order']:
                    values = request.GET.getlist(key)
                    if len(values) == 1:
                        params.append(f"{key}={values[0]}")
                    else:
                        params.append(f"{key}={','.join(sorted(values))}")
            else:
                values = request.GET.getlist(key)
                if len(values) == 1:
                    params.append(f"{key}={values[0]}")
                else:
                    params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params) if params else 'empty'
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        prefix = 'organism_filter_stats' if for_filter_stats else 'organism_data'
        return f'{prefix}:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        # 检查所有可能的过滤参数
        filter_params = [
            'search', 'level', 'compound_count_min', 'compound_count_max'
        ]
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request):
        try:
            # Get search parameter
            search_term = request.GET.get('search', '').strip()
            
            # Get pagination parameters
            page = request.GET.get('page', 1)
            per_page = request.GET.get('per_page', 20)
            
            try:
                page = int(page)
                per_page = int(per_page)
            except (ValueError, TypeError):
                page = 1
                per_page = 20
            
            # Get filter parameters
            level_filter = request.GET.get('level', '')
            compound_count_min = request.GET.get('compound_count_min', '')
            compound_count_max = request.GET.get('compound_count_max', '')
            
            # Get sort parameters
            sort_column = request.GET.get('sort_column', None)
            sort_order = request.GET.get('sort_order', 'asc').lower()
            
            # Validate sort_order
            if sort_order not in ['asc', 'desc']:
                sort_order = 'asc'
            
            # Map column index to database column name
            column_mapping = {
                '0': 'o.Organism_Id',
                '1': 'o.Organism_Name',
                '2': 'o.Level',
                '3': 'o.Direct_Parent',
                '4': 'compound_count'
            }
            
            # Get sort column name, default to Organism_Id if sort_column is provided
            # If sort_column is None, use default sorting (Organism_Id)
            if sort_column is not None:
                sort_column_name = column_mapping.get(sort_column, 'o.Organism_Id')
            else:
                # Default sorting by Organism_Id
                sort_column_name = 'o.Organism_Id'
                sort_order = 'asc'
            
            # Special handling for sorting:
            # 1. Direct_Parent not NULL should be at the front
            # 2. Species with '[' or ''' symbols should be at the end
            # This applies to default sorting and Organism_Name sorting
            if sort_column_name == 'o.Organism_Id' or sort_column_name == 'o.Organism_Name':
                # First priority: Direct_Parent not NULL at front (0 = not null, 1 = null)
                # Second priority: Names with '[' or '''' at the end (0 = no special chars, 1 = has special chars)
                # Third priority: The actual sort column
                sort_column_name = f"CASE WHEN o.Direct_Parent IS NULL OR o.Direct_Parent = '' THEN 1 ELSE 0 END, CASE WHEN (o.Organism_Name LIKE '%%[%%' OR o.Organism_Name LIKE '%%''%%') THEN 1 ELSE 0 END, {sort_column_name}"
            
            # Get all organisms data with optional search and filter
            # 只查询必要字段：Organism_Id, Organism_Name, Level, Direct_Parent, Np_count
            from django.db import connection
            with connection.cursor() as cursor:
                # Build WHERE conditions
                where_conditions = []
                params = []
                
                # Search filter
                if search_term:
                    # Check if search_term matches a Level value first
                    level_check_query = """
                        SELECT 1
                        FROM nps_organism
                        WHERE Level = %s
                        LIMIT 1
                    """
                    cursor.execute(level_check_query, [search_term])
                    is_level_match = cursor.fetchone() is not None
                    
                    if is_level_match:
                        where_conditions.append("o.Level = %s")
                        params.append(search_term)
                    else:
                        # Search in Organism_Id, Organism_Name, and Tax_Id
                        where_conditions.append("(o.Organism_Id LIKE %s OR o.Organism_Name LIKE %s OR o.Tax_Id LIKE %s)")
                        search_pattern = f'%{search_term}%'
                        params.extend([search_pattern, search_pattern, search_pattern])
                
                # Level filter
                if level_filter:
                    levels = [l.strip() for l in level_filter.split(',') if l.strip()]
                    if levels:
                        placeholders = ','.join(['%s'] * len(levels))
                        where_conditions.append(f"o.Level IN ({placeholders})")
                        params.extend(levels)
                
                # Compound count filter
                if compound_count_min:
                    try:
                        min_count = int(compound_count_min)
                        where_conditions.append("COALESCE(o.Np_count, 0) >= %s")
                        params.append(min_count)
                    except ValueError:
                        pass
                
                if compound_count_max:
                    try:
                        max_count = int(compound_count_max)
                        where_conditions.append("COALESCE(o.Np_count, 0) <= %s")
                        params.append(max_count)
                    except ValueError:
                        pass
                
                # Build WHERE clause
                where_clause = ""
                if where_conditions:
                    where_clause = "WHERE " + " AND ".join(where_conditions)
                
                # Get total count first (before pagination)
                count_query = f"""
                    SELECT COUNT(*)
                    FROM nps_organism o
                    {where_clause}
                """
                cursor.execute(count_query, params)
                total_count = cursor.fetchone()[0]
                
                # Calculate pagination
                total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
                page = max(1, min(page, total_pages))  # Ensure page is within valid range
                offset = (page - 1) * per_page
                
                # Build main query with pagination
                base_query = f"""
                    SELECT 
                        o.Organism_Id,
                        o.Organism_Name,
                        o.Level,
                        o.Direct_Parent,
                        COALESCE(o.Np_count, 0) as compound_count
                    FROM nps_organism o
                    {where_clause}
                    ORDER BY {sort_column_name} {sort_order.upper()}
                    LIMIT %s OFFSET %s
                """
                cursor.execute(base_query, params + [per_page, offset])
                
                # Convert to list of dictionaries - 只包含必要字段
                columns = [col[0] for col in cursor.description]
                organisms = [dict(zip(columns, row)) for row in cursor.fetchall()]
            
            # Get filter statistics (only on first page load or when filters change)
            # For performance, we can skip filter_stats if not needed
            filter_stats = None
            if page == 1:  # Only calculate filter stats on first page
                # Generate cache key for filter stats (based on filter parameters only)
                filter_stats_cache_key = self._generate_cache_key(request, for_filter_stats=True)
                
                # Check cache for filter stats
                cached_filter_stats = cache.get(filter_stats_cache_key)
                if cached_filter_stats is not None:
                    filter_stats = cached_filter_stats
                else:
                    # Get all organisms for filter stats (without pagination)
                    with connection.cursor() as cursor:
                        stats_query = f"""
                            SELECT 
                                o.Organism_Id,
                                o.Level,
                                COALESCE(o.Np_count, 0) as compound_count
                            FROM nps_organism o
                            {where_clause}
                        """
                        cursor.execute(stats_query, params)
                        columns = [col[0] for col in cursor.description]
                        all_organisms = [dict(zip(columns, row)) for row in cursor.fetchall()]
                        
                        organism_view = OrganismView()
                        filter_stats = organism_view.get_filter_stats(all_organisms)
                        
                        # Cache filter stats - 优化缓存策略：无过滤条件缓存更长时间（24小时），有过滤条件缓存1小时
                        has_filters = self._has_filters(request)
                        cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
                        cache.set(filter_stats_cache_key, filter_stats, cache_timeout)
            
            # Prepare response data
            response_data = {
                'data': organisms,
                'total': total_count,
                'page': page,
                'total_pages': total_pages,
                'per_page': per_page,
            }
            
            # Add filter_stats if available
            if filter_stats:
                response_data['filter_stats'] = filter_stats
            
            return JsonResponse(response_data)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'error': str(e),
                'data': [],
                'total': 0,
                'page': 1,
                'total_pages': 1,
                'per_page': per_page if 'per_page' in locals() else 20,
                'filter_stats': {
                    'level_stats': [],
                    'compound_stats': [],
                    'total_count': 0
                }
            }, status=500)


@csrf_exempt
@require_http_methods(["POST"])
def download_tsv(request):
    """Download TSV file with selected natural products data"""
    np_ids = request.POST.getlist('np_ids')
    
    if not np_ids:
        return HttpResponse("No compounds selected", status=400)
    
    # Get the natural products data
    compounds = NpsPhysiChemProperties.objects.filter(NP_Id__in=np_ids)
    
    # Create CSV response
    response = HttpResponse(content_type='text/tab-separated-values')
    response['Content-Disposition'] = f'attachment; filename="npactivitydb_{len(np_ids)}_compounds.tsv"'
    
    # Write CSV data
    writer = csv.writer(response, delimiter='\t')
    
    # Write header - only include fields that actually exist in the model
    header = [
        'NP_Id', 'NP_Name', 'COCONUTId', 'CHEMBLId', 'PubChemId', 
        'Molecular_Formula', 'Molecular_Weight', 'canonical_smiles',
        'Standard_InChI', 'Standard_InChI_Key', 'Iupac_name', 'Synonyms',
        'Total_atom_number', 'Aromatic_Ring_Count', 'Rotatable_Bond_count',
        'Minimal_number_of_rings', 'Alogp', 'TopoPSA', 'Fsp3',
        'Hydrogen_Bond_Acceptor_Count', 'Hydrogen_Bond_Donor_Count',
        'Heavy_atom_number'
    ]
    writer.writerow(header)
    
    # Write data rows
    for compound in compounds:
        row = [
            compound.NP_Id,
            compound.NP_Name or '',
            compound.COCONUTId or '',
            compound.CHEMBLId or '',
            compound.PubChemId or '',
            compound.Molecular_Formula or '',
            compound.Molecular_Weight or '',
            compound.canonical_smiles or '',
            compound.Standard_InChI or '',
            compound.Standard_InChI_Key or '',
            compound.Iupac_name or '',
            compound.Synonyms or '',
            compound.Total_atom_number or '',
            compound.Aromatic_Ring_Count or '',
            compound.Rotatable_Bond_count or '',
            compound.Minimal_number_of_rings or '',
            compound.Alogp or '',
            compound.TopoPSA or '',
            compound.Fsp3 or '',
            compound.Hydrogen_Bond_Acceptor_Count or '',
            compound.Hydrogen_Bond_Donor_Count or '',
            compound.Heavy_atom_number or ''
        ]
        writer.writerow(row)
    
    return response


@csrf_exempt
@require_http_methods(["POST"])
def download_sdf(request):
    """Download SDF file with selected natural products structures"""
    np_ids = request.POST.getlist('np_ids')
    
    if not np_ids:
        return HttpResponse("No compounds selected", status=400)
    
    # Get the SDF data
    structures = NPS2D.objects.filter(NP_Id__in=np_ids)
    
    # Create SDF response
    response = HttpResponse(content_type='chemical/x-mdl-sdfile')
    response['Content-Disposition'] = f'attachment; filename="npactivitydb_{len(np_ids)}_structures.sdf"'
    
    # Combine all SDF structures with NP_Id added
    sdf_content = ""
    for structure in structures:
        # Parse the SDF content to add NP_Id property
        sdf_lines = structure.sdf.strip().split('\n')
        
        # Find the end of the structure (before $$$$)
        end_index = -1
        for i, line in enumerate(sdf_lines):
            if line.strip() == '$$$$':
                end_index = i
                break
        
        if end_index == -1:
            # If no $$$$ found, append NP_Id at the end
            sdf_content += structure.sdf
            sdf_content += f"\n> <NP_Id>\n{structure.NP_Id}\n\n$$$$\n"
        else:
            # Insert NP_Id before $$$$
            modified_lines = sdf_lines[:end_index]
            modified_lines.append("> <NP_Id>")
            modified_lines.append(structure.NP_Id)
            modified_lines.append("")
            modified_lines.append("$$$$")
            sdf_content += "\n".join(modified_lines) + "\n"
    
    response.write(sdf_content)
    return response


def download_full_2d_sdf(request):
    """Download all 2D SDF structures as a compressed file (streaming)"""
    import gzip
    import io
    
    def sdf_generator():
        """生成器函数，流式输出压缩的SDF数据"""
        # 创建缓冲区用于gzip压缩
        buffer = io.BytesIO()
        gz_file = gzip.GzipFile(fileobj=buffer, mode='wb', compresslevel=6)
        
        try:
            batch_size = 1000
            offset = 0
            
            while True:
                # 批量查询数据
                structures = NPS2D.objects.all()[offset:offset + batch_size]
                structures_list = list(structures)
                
                if not structures_list:
                    break
                
                for structure in structures_list:
                    # 处理SDF内容
                    sdf_lines = structure.sdf.strip().split('\n')
                    
                    # 确保SDF格式正确
                    end_index = -1
                    for i, line in enumerate(sdf_lines):
                        if line.strip() == '$$$$':
                            end_index = i
                            break
                    
                    if end_index == -1:
                        sdf_content = structure.sdf.strip()
                        sdf_content += f"\n> <NP_Id>\n{structure.NP_Id}\n\n$$$$\n"
                    else:
                        modified_lines = sdf_lines[:end_index]
                        modified_lines.append("> <NP_Id>")
                        modified_lines.append(structure.NP_Id)
                        modified_lines.append("")
                        modified_lines.append("$$$$")
                        sdf_content = "\n".join(modified_lines) + "\n"
                    
                    gz_file.write(sdf_content.encode('utf-8'))
                
                # 刷新并输出当前批次的数据
                gz_file.flush()
                buffer.seek(0)
                data = buffer.read()
                if data:
                    yield data
                
                # 清空缓冲区继续下一批
                buffer.seek(0)
                buffer.truncate()
                
                offset += batch_size
        
        finally:
            # 关闭gzip文件并输出剩余数据
            gz_file.close()
            buffer.seek(0)
            remaining_data = buffer.read()
            if remaining_data:
                yield remaining_data
    
    # 使用StreamingHttpResponse进行流式响应
    response = StreamingHttpResponse(sdf_generator(), content_type='application/gzip')
    response['Content-Disposition'] = 'attachment; filename="NatActome_2D.sdf.gz"'
    
    return response


def download_bioactivity_brief(request):
    """Download bioactivity brief summary as a TSV file (streaming)"""
    def tsv_generator():
        """生成器函数，流式输出TSV数据"""
        # 定义所有字段
        field_names = ['Id', 'NP_Id', 'Target_Id', 'Bioactivity']
        
        # 写入表头
        header_line = '\t'.join(field_names) + '\n'
        yield header_line
        
        batch_size = 1000
        offset = 0
        
        while True:
            # 批量查询数据
            bioactivities = NpsBioactivityNum.objects.all()[offset:offset + batch_size]
            bioactivities_list = list(bioactivities)
            
            if not bioactivities_list:
                break
            
            for bioactivity in bioactivities_list:
                # 构建数据行
                row_data = []
                for field_name in field_names:
                    value = getattr(bioactivity, field_name, '')
                    if value is None:
                        row_data.append('')
                    else:
                        str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                        row_data.append(str_value)
                
                row_line = '\t'.join(row_data) + '\n'
                yield row_line
            
            offset += batch_size
    
    response = StreamingHttpResponse(tsv_generator(), content_type='text/tab-separated-values')
    response['Content-Disposition'] = 'attachment; filename=NatActome_bioactivity_brief.tsv"'
    
    return response


def download_full_3d_sdf(request):
    """Download all 3D SDF structures as a compressed file (streaming)"""
    import gzip
    import io
    
    def sdf_generator():
        """生成器函数，流式输出压缩的SDF数据"""
        # 创建缓冲区用于gzip压缩
        buffer = io.BytesIO()
        gz_file = gzip.GzipFile(fileobj=buffer, mode='wb', compresslevel=6)
        
        try:
            batch_size = 1000
            offset = 0
            
            while True:
                # 批量查询数据
                structures = NPS3D.objects.all()[offset:offset + batch_size]
                structures_list = list(structures)
                
                if not structures_list:
                    break
                
                for structure in structures_list:
                    # 处理SDF内容
                    sdf_lines = structure.sdf.strip().split('\n')
                    
                    # 确保SDF格式正确
                    end_index = -1
                    for i, line in enumerate(sdf_lines):
                        if line.strip() == '$$$$':
                            end_index = i
                            break
                    
                    if end_index == -1:
                        sdf_content = structure.sdf.strip()
                        sdf_content += f"\n> <NP_Id>\n{structure.NP_Id}\n\n$$$$\n"
                    else:
                        modified_lines = sdf_lines[:end_index]
                        modified_lines.append("> <NP_Id>")
                        modified_lines.append(structure.NP_Id)
                        modified_lines.append("")
                        modified_lines.append("$$$$")
                        sdf_content = "\n".join(modified_lines) + "\n"
                    
                    gz_file.write(sdf_content.encode('utf-8'))
                
                # 刷新并输出当前批次的数据
                gz_file.flush()
                buffer.seek(0)
                data = buffer.read()
                if data:
                    yield data
                
                # 清空缓冲区继续下一批
                buffer.seek(0)
                buffer.truncate()
                
                offset += batch_size
        
        finally:
            # 关闭gzip文件并输出剩余数据
            gz_file.close()
            buffer.seek(0)
            remaining_data = buffer.read()
            if remaining_data:
                yield remaining_data
    
    # 使用StreamingHttpResponse进行流式响应
    response = StreamingHttpResponse(sdf_generator(), content_type='application/gzip')
    response['Content-Disposition'] = 'attachment; filename="NatActome_3D.sdf.gz"'
    
    return response


def download_full_properties_tsv(request):
    """Download all physicochemical properties as a compressed TSV file (streaming)"""
    import gzip
    import io
    import csv
    
    def tsv_generator():
        """生成器函数，流式输出压缩的TSV数据"""
        # 创建缓冲区用于gzip压缩
        buffer = io.BytesIO()
        gz_file = gzip.GzipFile(fileobj=buffer, mode='wb', compresslevel=6)
        
        try:
            # 定义所有字段（排除二进制指纹字段）
            field_names = [
                'NP_Id', 'NP_Name', 'COCONUTId', 'CHEMBLId', 'PubChemId',
                'Molecular_Formula', 'Molecular_Weight', 'canonical_smiles',
                'Standard_InChI', 'Standard_InChI_Key', 'Iupac_name', 'Synonyms',
                'Total_atom_number', 'Aromatic_Ring_Count', 'Rotatable_Bond_count',
                'Minimal_number_of_rings', 'Alogp', 'TopoPSA', 'Fsp3',
                'Hydrogen_Bond_Acceptor_Count', 'Hydrogen_Bond_Donor_Count',
                'Heavy_atom_number', 'num_species', 'num_target', 'num_bioactivities'
            ]
            
            # 写入表头
            header_line = '\t'.join(field_names) + '\n'
            gz_file.write(header_line.encode('utf-8'))
            
            batch_size = 1000
            offset = 0
            
            while True:
                # 批量查询数据
                properties = NpsPhysiChemProperties.objects.all()[offset:offset + batch_size]
                properties_list = list(properties)
                
                if not properties_list:
                    break
                
                for prop in properties_list:
                    # 构建数据行
                    row_data = []
                    for field_name in field_names:
                        value = getattr(prop, field_name, '')
                        # 处理 None 值和特殊字符
                        if value is None:
                            row_data.append('')
                        else:
                            # 转换为字符串并处理制表符和换行符
                            str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                            row_data.append(str_value)
                    
                    row_line = '\t'.join(row_data) + '\n'
                    gz_file.write(row_line.encode('utf-8'))
                
                # 刷新并输出当前批次的数据
                gz_file.flush()
                buffer.seek(0)
                data = buffer.read()
                if data:
                    yield data
                
                # 清空缓冲区继续下一批
                buffer.seek(0)
                buffer.truncate()
                
                offset += batch_size
        
        finally:
            # 关闭gzip文件并输出剩余数据
            gz_file.close()
            buffer.seek(0)
            remaining_data = buffer.read()
            if remaining_data:
                yield remaining_data
    
    # 使用StreamingHttpResponse进行流式响应
    response = StreamingHttpResponse(tsv_generator(), content_type='application/gzip')
    response['Content-Disposition'] = 'attachment; filename="NatActome_properties.tsv.gz"'
    
    return response


def download_targets_organism(request):
    """Download organism targets as a TSV file (streaming)"""
    def tsv_generator():
        """生成器函数，流式输出TSV数据"""
        # 定义所有字段
        field_names = [
            'Target_Organism_Id', 'Target_Organism_Name', 'Target_Type', 
            'Tax_ID', 'Superkingdom', 'Kingdom', 'Phylum', 'Class', 
            'Order', 'Family', 'Genus', 'num_nps', 'num_bioactivities'
        ]
        
        # 写入表头
        header_line = '\t'.join(field_names) + '\n'
        yield header_line
        
        batch_size = 1000
        offset = 0
        
        while True:
            # 批量查询数据
            targets = NpsTargetOrganism.objects.all()[offset:offset + batch_size]
            targets_list = list(targets)
            
            if not targets_list:
                break
            
            for target in targets_list:
                # 构建数据行
                row_data = []
                for field_name in field_names:
                    value = getattr(target, field_name, '')
                    if value is None:
                        row_data.append('')
                    else:
                        str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                        row_data.append(str_value)
                
                row_line = '\t'.join(row_data) + '\n'
                yield row_line
            
            offset += batch_size
    
    response = StreamingHttpResponse(tsv_generator(), content_type='text/tab-separated-values')
    response['Content-Disposition'] = 'attachment; filename="NatActome_targets_organism.tsv"'
    
    return response


def download_targets_cellline(request):
    """Download cell line targets as a TSV file (streaming)"""
    def tsv_generator():
        """生成器函数，流式输出TSV数据"""
        # 定义所有字段
        field_names = [
            'Target_CellLine_Id', 'Target_CellLine_Name', 'CHEMBL_Id', 
            'Target_Type', 'Category', 'Description', 'Synonyms', 
            'Target_Organism_ID', 'Target_Organism_Name', 'Cellosaurus_ID', 
            'Cell_Line_Ontology', 'Experimental_Factor_Ontology', 
            'num_nps', 'num_bioactivities'
        ]
        
        # 写入表头
        header_line = '\t'.join(field_names) + '\n'
        yield header_line
        
        batch_size = 1000
        offset = 0
        
        while True:
            # 批量查询数据
            targets = NpsTargetCellline.objects.all()[offset:offset + batch_size]
            targets_list = list(targets)
            
            if not targets_list:
                break
            
            for target in targets_list:
                # 构建数据行
                row_data = []
                for field_name in field_names:
                    value = getattr(target, field_name, '')
                    if value is None:
                        row_data.append('')
                    else:
                        str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                        row_data.append(str_value)
                
                row_line = '\t'.join(row_data) + '\n'
                yield row_line
            
            offset += batch_size
    
    response = StreamingHttpResponse(tsv_generator(), content_type='text/tab-separated-values')
    response['Content-Disposition'] = 'attachment; filename="NatActome_targets_cellline.tsv"'
    
    return response


def download_targets_protein(request):
    """Download protein targets as a TSV file (streaming)"""
    def tsv_generator():
        """生成器函数，流式输出TSV数据"""
        # 定义所有字段
        field_names = [
            'Target_Protein_Id', 'Target_Protein_Name', 'Target_Type', 
            'Target_Organism_ID', 'Target_Organism_Name', 'UniProt_ID', 
            'Protein_family', 'num_nps', 'num_bioactivities'
        ]
        
        # 写入表头
        header_line = '\t'.join(field_names) + '\n'
        yield header_line
        
        batch_size = 1000
        offset = 0
        
        while True:
            # 批量查询数据
            targets = NpsTargetProtein.objects.all()[offset:offset + batch_size]
            targets_list = list(targets)
            
            if not targets_list:
                break
            
            for target in targets_list:
                # 构建数据行
                row_data = []
                for field_name in field_names:
                    value = getattr(target, field_name, '')
                    if value is None:
                        row_data.append('')
                    else:
                        str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                        row_data.append(str_value)
                
                row_line = '\t'.join(row_data) + '\n'
                yield row_line
            
            offset += batch_size
    
    response = StreamingHttpResponse(tsv_generator(), content_type='text/tab-separated-values')
    response['Content-Disposition'] = 'attachment; filename="NatActome_targets_protein.tsv"'
    
    return response


def download_targets_other(request):
    """Download other targets as a TSV file (streaming)"""
    def tsv_generator():
        """生成器函数，流式输出TSV数据"""
        # 定义所有字段
        field_names = [
            'Target_Other_Id', 'Target_Other_Name', 'Target_Type', 
            'Target_Organism_ID', 'Target_Organism_Name', 'CHEMBL_Id', 
            'num_nps', 'num_bioactivities'
        ]
        
        # 写入表头
        header_line = '\t'.join(field_names) + '\n'
        yield header_line
        
        batch_size = 1000
        offset = 0
        
        while True:
            # 批量查询数据
            targets = NpsTargetOther.objects.all()[offset:offset + batch_size]
            targets_list = list(targets)
            
            if not targets_list:
                break
            
            for target in targets_list:
                # 构建数据行
                row_data = []
                for field_name in field_names:
                    value = getattr(target, field_name, '')
                    if value is None:
                        row_data.append('')
                    else:
                        str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                        row_data.append(str_value)
                
                row_line = '\t'.join(row_data) + '\n'
                yield row_line
            
            offset += batch_size
    
    response = StreamingHttpResponse(tsv_generator(), content_type='text/tab-separated-values')
    response['Content-Disposition'] = 'attachment; filename="NatActome_targets_other.tsv"'
    
    return response


def download_species_source(request):
    """Download species source data as a TSV file (streaming)"""
    def tsv_generator():
        """生成器函数，流式输出TSV数据"""
        # 定义所有字段
        field_names = [
            'SS_Id', 'NP_Id', 'Organism_Id', 
            'Collected_Database', 'Collected_Database_Id'
        ]
        
        # 写入表头
        header_line = '\t'.join(field_names) + '\n'
        yield header_line
        
        batch_size = 1000
        offset = 0
        
        while True:
            # 批量查询数据
            species_sources = NpsSpeciesSource.objects.all()[offset:offset + batch_size]
            species_sources_list = list(species_sources)
            
            if not species_sources_list:
                break
            
            for species_source in species_sources_list:
                # 构建数据行
                row_data = []
                for field_name in field_names:
                    value = getattr(species_source, field_name, '')
                    if value is None:
                        row_data.append('')
                    else:
                        str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                        row_data.append(str_value)
                
                row_line = '\t'.join(row_data) + '\n'
                yield row_line
            
            offset += batch_size
    
    response = StreamingHttpResponse(tsv_generator(), content_type='text/tab-separated-values')
    response['Content-Disposition'] = 'attachment; filename="NatActome_species_source.tsv"'
    
    return response


def download_degs(request):
    """Download differentially expressed genes (DEGs) data as a TSV file (streaming)"""
    def tsv_generator():
        """生成器函数，流式输出TSV数据"""
        # 定义所有字段
        field_names = [
            'Id', 'NP_Id', 'cell_name', 'pert_dose', 'pert_time', 'allgene'
        ]
        
        # 写入表头
        header_line = '\t'.join(field_names) + '\n'
        yield header_line
        
        batch_size = 1000
        offset = 0
        
        while True:
            # 批量查询数据
            gene_expressions = NpsGeneexpression.objects.all()[offset:offset + batch_size]
            gene_expressions_list = list(gene_expressions)
            
            if not gene_expressions_list:
                break
            
            for gene_expression in gene_expressions_list:
                # 构建数据行
                row_data = []
                for field_name in field_names:
                    value = getattr(gene_expression, field_name, '')
                    if value is None:
                        row_data.append('')
                    else:
                        str_value = str(value).replace('\t', ' ').replace('\n', ' ').replace('\r', '')
                        row_data.append(str_value)
                
                row_line = '\t'.join(row_data) + '\n'
                yield row_line
            
            offset += batch_size
    
    response = StreamingHttpResponse(tsv_generator(), content_type='text/tab-separated-values')
    response['Content-Disposition'] = 'attachment; filename="NatActome_DEGs.tsv"'
    
    return response


def download_activity_benchmark(request):
    """Download bioactivity benchmark data as a complete TSV file, filtered by bioactivity type and activity value segment."""
    # 获取参数
    bioactivity = request.GET.get('bioactivity', '')
    segment = request.GET.get('segment', '')

    # 分段阈值规则统一由 services/benchmark_segments 提供（与 Download 页展示保持一致）
    try:
        query = build_benchmark_query(bioactivity, segment)
    except InvalidBenchmarkSelection as exc:
        return HttpResponse(str(exc), status=400)

    # 输出版本对应 nps_activity_benchbark 新结构：
    # NP_Id, Bioactivity, Target_Id, Activity_Type, Unit, Relation, Value, ActivityIds
    field_specs = [
        ('NP_Id', 'NP_Id'),
        ('Bioactivity', 'Bioactivity'),
        ('Target_Id', 'Target_Id'),
        ('Activity_Type', 'Activity_Type'),
        ('Unit', 'Unit'),
        ('Relation', 'Relation'),
        ('Value', 'Value'),
        ('ActivityIds', 'ActivityIds'),
    ]
    select_attrs = [key for key, _ in field_specs]

    def clean(value):
        if value is None:
            return ''
        # Value 在模型中按 FloatField 读取；若数据库驱动返回 float 则按数值格式化，
        # 否则保留原字符串（.values() 通常直接返回 DB 原始 varchar，避免 30 -> 30.0）。
        if isinstance(value, float):
            value = '%.15g' % value
        else:
            value = str(value)
        return value.replace('\t', ' ').replace('\n', ' ').replace('\r', '')

    # 在请求线程内一次性构建完整 TSV，再用带 Content-Length 的普通 HttpResponse 返回。
    #
    # 之前把数据库查询放在 StreamingHttpResponse 的生成器里：生成器是在视图返回后
    # 才被 WSGI 服务器迭代执行的，此时本次请求的数据库连接/事务可能已经结束，一旦
    # 中途某个查询出错，分块传输会被中断，浏览器就会留下“未确认 xxx.crdownload”的
    # 残缺文件。每个分段的体量只有几 MB，整体构建完全可行，且响应能带上 Content-Length，
    # 浏览器可以正确确认并命名为 .tsv 文件。
    rows = (
        NpsActivityBenchbark.objects
        .filter(query)
        .order_by('ActivityIds')
        .values(*select_attrs)
    )

    lines = ['\t'.join(header for _, header in field_specs)]
    for row in rows:
        lines.append('\t'.join(clean(row.get(key)) for key, _ in field_specs))
    content = '\n'.join(lines) + '\n'

    # 生成文件名
    bioactivity_safe = bioactivity.replace(' ', '_').replace('/', '_')
    filename = f"NatActome_activity_{bioactivity_safe}_segment_{segment}.tsv"

    response = HttpResponse(content, content_type='text/tab-separated-values; charset=utf-8')
    response['Content-Disposition'] = f'attachment; filename="{filename}"'
    # 显式给出中文文件名与长度，确保浏览器能识别为可保存的完整文件
    response['Content-Length'] = len(response.content)

    return response


QUALITATIVE_BIOACTIVITY_FIELDS = (
    'ActivityId', 'Collect_Database', 'Collect_Database_Id',
    'NP_Id', 'Reference', 'Reference_Type', 'Bioactivity',
)

CLASSIFICATION_BENCHMARK_FIELDS = (
    'NP_Id', 'canonical_smiles', 'Bioactivity', 'Label',
    'Total_Target_Count', 'Positive_Target_Count', 'Negative_Target_Count',
    'Uncertain_Target_Count', 'Positive_Target_Ids', 'Negative_Target_Ids',
    'Uncertain_Target_Ids', 'Mixed_Evidence', 'Total_Record_Count',
    'Positive_Record_Count', 'Negative_Record_Count', 'Uncertain_Record_Count',
)


def _clean_tsv_cell(value):
    if value is None:
        return ''
    if isinstance(value, float):
        value = '%.15g' % value
    else:
        value = str(value)
    return value.replace('\t', ' ').replace('\n', ' ').replace('\r', '')


def _build_table_tsv_response(model, field_names, filename, order_by=None):
    """Build a complete TSV download in the request thread with Content-Length."""
    qs = model.objects.all()
    if order_by:
        qs = qs.order_by(*order_by)
    rows = qs.values_list(*field_names)

    lines = ['\t'.join(field_names)]
    for row in rows:
        lines.append('\t'.join(_clean_tsv_cell(value) for value in row))
    content = '\n'.join(lines) + '\n'

    response = HttpResponse(content, content_type='text/tab-separated-values; charset=utf-8')
    response['Content-Disposition'] = f'attachment; filename="{filename}"'
    response['Content-Length'] = len(response.content)
    return response


def download_qualitative_bioactivity_dataset(request):
    """Download standardized qualitative bioactivity annotations as TSV."""
    return _build_table_tsv_response(
        QualitativeBioactivityDataset,
        QUALITATIVE_BIOACTIVITY_FIELDS,
        'NatActome_qualitative_bioactivity_dataset.tsv',
        order_by=('ActivityId',),
    )


def download_bioactivity_classification_benchmark(request):
    """Download NP-level bioactivity classification benchmark as TSV."""
    return _build_table_tsv_response(
        BioactivityClassificationBenchmark,
        CLASSIFICATION_BENCHMARK_FIELDS,
        'NatActome_bioactivity_classification_benchmark.tsv',
        order_by=('NP_Id', 'Bioactivity'),
    )


def new_dataset_file_sizes():
    """Estimate TSV byte sizes for the two new datasets from current table content."""
    from django.db import connection

    def size_expr(fields):
        parts = [f"CHAR_LENGTH(COALESCE(`{name}`, ''))" for name in fields]
        # one TAB between columns plus one trailing newline per row
        return ' + '.join(parts) + f' + {len(fields)}'

    sql = f"""
        SELECT 'qualitative' AS dataset, COUNT(*) AS row_count,
               COALESCE(SUM({size_expr(QUALITATIVE_BIOACTIVITY_FIELDS)}), 0) AS est_bytes
        FROM qualitative_bioactivity_dataset
        UNION ALL
        SELECT 'classification' AS dataset, COUNT(*) AS row_count,
               COALESCE(SUM({size_expr(CLASSIFICATION_BENCHMARK_FIELDS)}), 0) AS est_bytes
        FROM bioactivity_classification_benchmark
    """
    with connection.cursor() as cursor:
        cursor.execute(sql)
        rows = cursor.fetchall()

    sizes = {row[0]: row[2] for row in rows}
    return {
        'qualitative': format_byte_size(sizes.get('qualitative', 0)),
        'classification': format_byte_size(sizes.get('classification', 0)),
    }


def sdf_to_svg(sdf_content, width=200, height=150):
    """
    Convert SDF content to SVG representation using RDKit
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw
        
        # Check if SDF content is valid
        if not sdf_content or not isinstance(sdf_content, (str, bytes)):
            logger.warning(f"Invalid SDF content type: {type(sdf_content)}")
            return None
        
        # Convert bytes to string if needed
        if isinstance(sdf_content, bytes):
            try:
                sdf_content = sdf_content.decode('utf-8', errors='ignore')
            except Exception as e:
                logger.warning(f"Error decoding SDF content: {e}")
                return None
        
        # Parse SDF content
        try:
            suppl = Chem.SDMolSupplier()
            suppl.SetData(sdf_content)
        except Exception as e:
            logger.warning(f"Error creating SDMolSupplier: {e}")
            # Try alternative parsing method
            try:
                from io import StringIO
                suppl = Chem.SDMolSupplier()
                suppl.SetData(sdf_content)
            except Exception as e2:
                logger.error(f"Error parsing SDF content: {e2}")
                return None
        
        mol = None
        mol_count = 0
        for m in suppl:
            mol_count += 1
            if m is not None:
                mol = m
                break
        
        if mol is None:
            logger.warning(f"No valid molecule found in SDF (checked {mol_count} molecules)")
            return None
        
        # Sanitize molecule (fix common issues)
        try:
            # Try to sanitize the molecule
            from rdkit.Chem import SanitizeMol
            SanitizeMol(mol)
        except Exception as e:
            logger.warning(f"Error sanitizing molecule, continuing anyway: {e}")
            # Continue even if sanitization fails
        
        # Create SVG drawer with error handling
        try:
            drawer = Draw.MolDraw2DSVG(width, height)
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            
            # Get SVG data
            svg_data = drawer.GetDrawingText()
        except Exception as e:
            logger.error(f"Error drawing molecule: {e}")
            # Try with a simpler drawer
            try:
                from rdkit.Chem import rdDepictor
                rdDepictor.Compute2DCoords(mol)
                drawer = Draw.MolDraw2DSVG(width, height)
                drawer.DrawMolecule(mol)
                drawer.FinishDrawing()
                svg_data = drawer.GetDrawingText()
            except Exception as e2:
                logger.error(f"Error with alternative drawing method: {e2}")
                return None
        
        # Ensure UTF-8 encoding
        if isinstance(svg_data, bytes):
            svg_data = svg_data.decode('utf-8', errors='ignore')
        
        # Clean up SVG data
        if svg_data:
            # Replace iso-8859-1 with utf-8 in the XML declaration
            if svg_data.startswith('<?xml'):
                svg_data = svg_data.replace('encoding="iso-8859-1"', 'encoding="utf-8"')
                svg_data = svg_data.replace("encoding='iso-8859-1'", "encoding='utf-8'")
            
            # Ensure proper SVG structure
            if not svg_data.strip().startswith('<svg'):
                # If it doesn't start with svg, try to find the svg tag
                svg_start = svg_data.find('<svg')
                if svg_start != -1:
                    svg_data = svg_data[svg_start:]
                else:
                    logger.warning("SVG data doesn't contain <svg> tag")
                    return None
            
            # Ensure SVG has proper closing tag
            if not svg_data.strip().endswith('</svg>'):
                svg_data = svg_data.strip() + '</svg>'
            
            # Add proper XML declaration if missing
            if not svg_data.strip().startswith('<?xml'):
                svg_data = '<?xml version="1.0" encoding="UTF-8"?>\n' + svg_data
        
        return svg_data
        
    except ImportError:
        # If RDKit is not available, return a simple SVG placeholder
        logger.error("RDKit is not available")
        return f'''<?xml version="1.0" encoding="UTF-8"?>
<svg width="{width}" height="{height}" xmlns="http://www.w3.org/2000/svg">
    <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
    <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
        RDKit Not Available
    </text>
</svg>'''
    except Exception as e:
        logger.error(f"Error converting SDF to SVG: {e}", exc_info=True)
        return None


@cache_page(60 * 60 * 24)  # Cache for 24 hours
def structure_image(request, np_id):
    """
    Serve SVG structure image for a given NP_Id
    """
    try:
        # Get SDF data
        structure = NPS2D.objects.get(NP_Id=np_id)
        
        # Convert SDF to SVG
        svg_data = sdf_to_svg(structure.sdf, width=200, height=150)
        
        if svg_data:
            # Ensure proper encoding and content type
            response = HttpResponse(svg_data, content_type='image/svg+xml; charset=utf-8')
            response['Cache-Control'] = 'public, max-age=86400'  # 24 hours cache
            response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
            return response
        else:
            # Log warning when SDF conversion fails
            logger.warning(f"SDF to SVG conversion returned None for {np_id}")
            # Return SVG placeholder for invalid structure
            svg_placeholder = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg width="200" height="150" xmlns="http://www.w3.org/2000/svg">
    <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
    <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
        No Structure
    </text>
</svg>'''
            response = HttpResponse(svg_placeholder, content_type='image/svg+xml; charset=utf-8')
            response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
            return response
            
    except NPS2D.DoesNotExist:
        # Return SVG placeholder for missing structure
        svg_placeholder = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg width="200" height="150" xmlns="http://www.w3.org/2000/svg">
    <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
    <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
        No Structure
    </text>
</svg>'''
        response = HttpResponse(svg_placeholder, content_type='image/svg+xml; charset=utf-8')
        response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
        response['Access-Control-Allow-Methods'] = 'GET, OPTIONS'
        response['Access-Control-Allow-Headers'] = 'Content-Type'
        response['X-Content-Type-Options'] = 'nosniff'
        return response
    except Exception as e:
        # Log the error for debugging
        logger.error(f"Error generating structure image for {np_id}: {e}", exc_info=True)
        # Return SVG placeholder for errors
        svg_placeholder = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg width="200" height="150" xmlns="http://www.w3.org/2000/svg">
    <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
    <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
        No Structure
    </text>
</svg>'''
        response = HttpResponse(svg_placeholder, content_type='image/svg+xml; charset=utf-8')
        response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
        response['Access-Control-Allow-Methods'] = 'GET, OPTIONS'
        response['Access-Control-Allow-Headers'] = 'Content-Type'
        response['X-Content-Type-Options'] = 'nosniff'
        return response


def drug_structure_image(request, drug_id):
    """
    Serve SVG structure image for a given Drug_Id from nps_approved_drug table
    """
    try:
        # Get drug SDF data
        drug = NpsApprovedDrug.objects.get(Drug_Id=drug_id)
        
        if drug.sdf_2d:
            # Convert SDF to SVG
            svg_data = sdf_to_svg(drug.sdf_2d, width=200, height=150)
            
            if svg_data:
                # Ensure proper encoding and content type
                response = HttpResponse(svg_data, content_type='image/svg+xml; charset=utf-8')
                response['Cache-Control'] = 'public, max-age=86400'  # 24 hours cache
                response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
                return response
            else:
                # Return SVG placeholder for invalid structure
                svg_placeholder = f'''<svg width="200" height="150" xmlns="http://www.w3.org/2000/svg">
                    <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
                    <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
                        No Structure
                    </text>
                </svg>'''
                response = HttpResponse(svg_placeholder, content_type='image/svg+xml')
                response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
                return response
        else:
            # No SDF data available
            svg_placeholder = f'''<svg width="200" height="150" xmlns="http://www.w3.org/2000/svg">
                <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
                <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
                    No Structure
                </text>
            </svg>'''
            response = HttpResponse(svg_placeholder, content_type='image/svg+xml')
            response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
            return response
            
    except NpsApprovedDrug.DoesNotExist:
        # Return SVG placeholder for missing drug
        svg_placeholder = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg width="200" height="150" xmlns="http://www.w3.org/2000/svg">
    <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
    <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
        No Structure
    </text>
</svg>'''
        response = HttpResponse(svg_placeholder, content_type='image/svg+xml; charset=utf-8')
        response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
        response['Access-Control-Allow-Methods'] = 'GET, OPTIONS'
        response['Access-Control-Allow-Headers'] = 'Content-Type'
        response['X-Content-Type-Options'] = 'nosniff'
        return response
    except Exception as e:
        # Return SVG placeholder for errors
        svg_placeholder = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg width="200" height="150" xmlns="http://www.w3.org/2000/svg">
    <rect width="100%" height="100%" fill="#f8f9fa" stroke="#dee2e6" stroke-width="1"/>
    <text x="50%" y="50%" text-anchor="middle" font-family="Arial" font-size="12" fill="#666">
        Error Loading
    </text>
</svg>'''
        response = HttpResponse(svg_placeholder, content_type='image/svg+xml; charset=utf-8')
        response['Access-Control-Allow-Origin'] = '*'  # Allow CORS
        response['Access-Control-Allow-Methods'] = 'GET, OPTIONS'
        response['Access-Control-Allow-Headers'] = 'Content-Type'
        response['X-Content-Type-Options'] = 'nosniff'
        return response


def test_svg_generation(request):
    """
    Test view to check SVG generation
    """
    try:
        # Get a sample structure
        structure = NPS2D.objects.first()
        if structure:
            svg_data = sdf_to_svg(structure.sdf, width=300, height=200)
            if svg_data:
                return HttpResponse(svg_data, content_type='image/svg+xml')
            else:
                return HttpResponse("Failed to generate SVG", status=500)
        else:
            return HttpResponse("No structures found in database", status=404)
    except Exception as e:
        return HttpResponse(f"Error: {str(e)}", status=500)


def organism_detail(request, organism_id):
    """
    显示物种详细信息的页面
    """
    try:
        # 获取物种基本信息
        # 首先尝试通过Organism_Id查找，如果失败则通过Organism_Name查找
        try:
            organism = NpsOrganism.objects.get(Organism_Id=organism_id)
        except NpsOrganism.DoesNotExist:
            # 如果通过Organism_Id找不到，尝试通过Organism_Name查找
            organism = NpsOrganism.objects.get(Organism_Name=organism_id)
        
        # Compounds Summary 数据现在通过 AJAX API 异步加载
        # 相关数据查询逻辑已移至 OrganismCompoundsSummaryView
        
        # 获取Direct Children信息
        direct_children = []
        if organism.Level and organism.Level != "Species":
            # 根据Level确定查询条件
            if organism.Level == "Kingdom":
                # 查询Phylum级别的子分类
                direct_children = NpsOrganism.objects.filter(
                    Level="Phylum",
                    Kingdom=organism.Organism_Name
                ).values_list('Organism_Name', flat=True)
            elif organism.Level == "Phylum":
                # 查询Class级别的子分类
                direct_children = NpsOrganism.objects.filter(
                    Level="Class",
                    Phylum=organism.Organism_Name
                ).values_list('Organism_Name', flat=True)
            elif organism.Level == "Class":
                # 查询Order级别的子分类
                direct_children = NpsOrganism.objects.filter(
                    Level="Order",
                    Class=organism.Organism_Name
                ).values_list('Organism_Name', flat=True)
            elif organism.Level == "Order":
                # 查询Family级别的子分类
                direct_children = NpsOrganism.objects.filter(
                    Level="Family",
                    Order=organism.Organism_Name
                ).values_list('Organism_Name', flat=True)
            elif organism.Level == "Family":
                # 查询Genus级别的子分类
                direct_children = NpsOrganism.objects.filter(
                    Level="Genus",
                    Family=organism.Organism_Name
                ).values_list('Organism_Name', flat=True)
            elif organism.Level == "Genus":
                # 查询Species级别的子分类
                direct_children = NpsOrganism.objects.filter(
                    Level="Species",
                    Genus=organism.Organism_Name
                ).values_list('Organism_Name', flat=True)
        
        context = {
            'organism': organism,
            'direct_children': list(direct_children),
        }
        
        return render(request, 'organism_detail.html', context)
        
    except NpsOrganism.DoesNotExist:
        return render(request, 'organism_not_found.html', {'organism_id': organism_id})


class OrganismCompoundsSummaryView(View):
    """
    Organism Compounds Summary 数据 AJAX API 端点
    返回与指定 organism 相关的天然产物数据、统计信息和分子重量数据
    支持分页：page 和 per_page 参数，默认 per_page=10
    使用缓存提升性能：无过滤条件的查询缓存24小时，有过滤条件的缓存1小时
    """
    
    def _generate_cache_key(self, organism_id, request):
        """
        生成基于 organism_id 和所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = []
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键，包含 organism_id
        cache_key_str = f"organism_id={organism_id}|" + '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'organism_compounds_summary:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        # 检查分子重量筛选参数
        if request.GET.get('mw_min') or request.GET.get('mw_max'):
            return True
        # 搜索关键词也视为过滤条件
        if request.GET.get('search') or request.GET.get('q'):
            return True
        return False
    
    def get(self, request, organism_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(organism_id, request)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取分子重量筛选参数
            mw_min = request.GET.get('mw_min')
            mw_max = request.GET.get('mw_max')
            search_query = request.GET.get('search') or request.GET.get('q')
            if search_query is not None:
                search_query = search_query.strip()
            
            # 获取物种基本信息
            try:
                organism = NpsOrganism.objects.get(Organism_Id=organism_id)
            except NpsOrganism.DoesNotExist:
                # 如果通过Organism_Id找不到，尝试通过Organism_Name查找
                organism = NpsOrganism.objects.get(Organism_Name=organism_id)
            
            # 获取与该物种相关的天然产物信息
            from django.db import connection
            
            # 初始化变量（在 with 块外）
            natural_products = []
            np_stats = {}
            mw_stats = {}
            mw_values = []
            total_count = 0
            
            with connection.cursor() as cursor:
                # 根据物种的Level来确定查询条件
                level_field_mapping = {
                    'Kingdom': 'o.Kingdom',
                    'Phylum': 'o.Phylum', 
                    'Class': 'o.Class',
                    'Order': 'o.Order',
                    'Family': 'o.Family',
                    'Genus': 'o.Genus',
                    'Species': 'o.Species'
                }
                
                # 构建基础查询（用于统计总数和获取所有数据用于图表）
                # 构建 WHERE 条件
                where_conditions = []
                query_params = []
                join_clause = ""
                
                if organism.Level in level_field_mapping:
                    level_field = level_field_mapping[organism.Level]
                    where_conditions.append(f"{level_field} = %s")
                    query_params.append(organism.Organism_Name)
                    join_clause = "INNER JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id"
                else:
                    # 如果Level不在映射中，使用原有的查询逻辑
                    where_conditions.append("ss.Organism_Id = %s")
                    query_params.append(organism_id)
                
                # 添加分子重量筛选条件
                if mw_min:
                    try:
                        mw_min_val = float(mw_min)
                        where_conditions.append("p.Molecular_Weight >= %s")
                        query_params.append(mw_min_val)
                    except (ValueError, TypeError):
                        pass
                
                if mw_max:
                    try:
                        mw_max_val = float(mw_max)
                        where_conditions.append("p.Molecular_Weight < %s")
                        query_params.append(mw_max_val)
                    except (ValueError, TypeError):
                        pass

                # 添加搜索条件（在 NP_Id 和 NP_Name 上模糊匹配）
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("(LOWER(p.NP_Id) LIKE %s OR LOWER(p.NP_Name) LIKE %s)")
                    query_params.extend([search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建只返回必要字段的查询（用于分页数据，提高性能）
                # 前端实际使用的字段：NP_Id, NP_Name, num_species, num_target, num_bioactivities
                # Molecular_Weight 用于筛选，但不需要返回给前端（前端不显示）
                paginated_query_base = f"""
                    SELECT DISTINCT 
                        p.NP_Id,
                        p.NP_Name,
                        p.num_species,
                        p.num_target,
                        p.num_bioactivities
                    FROM nps_physi_chem_properties p
                    INNER JOIN nps_species_source ss ON p.NP_Id = ss.NP_Id
                    {join_clause}
                    WHERE {where_clause}
                    ORDER BY p.NP_Id
                """
                
                # 先获取总数（用于统计和分页）
                count_query = f"SELECT COUNT(*) FROM ({paginated_query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0]
                
                # 获取分页数据（只返回必要字段）
                offset = (page - 1) * per_page
                paginated_query = f"{paginated_query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                natural_products = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 为了计算统计信息（图表），需要获取所有数据的 Molecular_Weight（不考虑分子重量筛选）
                # 构建不包含分子重量筛选的查询条件
                stats_where_conditions = []
                stats_query_params = []
                
                if organism.Level in level_field_mapping:
                    level_field = level_field_mapping[organism.Level]
                    stats_where_conditions.append(f"{level_field} = %s")
                    stats_query_params.append(organism.Organism_Name)
                else:
                    stats_where_conditions.append("ss.Organism_Id = %s")
                    stats_query_params.append(organism_id)
                
                stats_where_clause = " AND ".join(stats_where_conditions)
                
                # 获取所有数据的 Molecular_Weight（用于图表统计）
                # 注意：应该获取每个 NP_Id 的 Molecular_Weight，而不是去重后的 Molecular_Weight
                # 这样才能确保柱状图统计的数量与总数统计一致
                mw_query = f"""
                    SELECT DISTINCT 
                        p.NP_Id,
                        p.Molecular_Weight
                    FROM nps_physi_chem_properties p
                    INNER JOIN nps_species_source ss ON p.NP_Id = ss.NP_Id
                    {join_clause}
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(mw_query, stats_query_params)
                all_natural_products_mw = [row[1] for row in cursor.fetchall() if row[1] is not None]
                
                # 查询所有数据的统计信息（不考虑分子重量筛选）
                stats_query = f"""
                    SELECT 
                        COUNT(*) as total_count,
                        COUNT(CASE WHEN p.Molecular_Weight IS NOT NULL AND p.Molecular_Weight != '' THEN 1 END) as with_molecular_weight,
                        COUNT(CASE WHEN p.canonical_smiles IS NOT NULL AND p.canonical_smiles != '' THEN 1 END) as with_smiles,
                        COUNT(CASE WHEN p.Standard_InChI IS NOT NULL AND p.Standard_InChI != '' THEN 1 END) as with_inchi
                    FROM nps_physi_chem_properties p
                    INNER JOIN nps_species_source ss ON p.NP_Id = ss.NP_Id
                    {join_clause}
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(stats_query, stats_query_params)
                stats_row = cursor.fetchone()
                
                np_stats = {
                    'total_count': total_count,  # 使用筛选后的总数（考虑分子重量筛选）
                    'with_molecular_weight': stats_row[1] if stats_row else 0,
                    'with_smiles': stats_row[2] if stats_row else 0,
                    'with_inchi': stats_row[3] if stats_row else 0,
                }
                
                # 组织 Molecular Weight 直方图数据（基于所有数据，不考虑筛选）
                mw_values = []
                for mw in all_natural_products_mw:
                    if mw is not None and mw != '' and str(mw).lower() != 'none':
                        try:
                            mw_values.append(float(mw))
                        except (TypeError, ValueError):
                            continue
                mw_stats = {
                    'total_count': len(mw_values)
                }
            
            # 计算分页信息（在 with 块外）
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'natural_products': natural_products,
                    'np_stats': np_stats,
                    'mw_stats': mw_stats,
                    'mw_values': mw_values,
                    'organism_id': organism.Organism_Id,
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsOrganism.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Organism not found: {organism_id}'
            }, status=404)
        except Exception as e:
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class CompoundSpeciesDataView(View):
    """
    Species Resources 数据 AJAX API 端点
    针对化合物物种来源提供服务器端分页、搜索和排序
    """
    def _generate_cache_key(self, request, np_id):
        import hashlib
        params = [f'np_id={np_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                params.append(f"{key}={','.join(sorted(values))}")
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'compound_species_data:{cache_key_hash}'

    def _has_filters(self, request):
        return any(request.GET.get(param) for param in ['search', 'kingdom', 'sort_column', 'sort_order'])

    def get(self, request, np_id):
        try:
            try:
                page = max(int(request.GET.get('page', 1)), 1)
            except (TypeError, ValueError):
                page = 1
            try:
                per_page = max(int(request.GET.get('per_page', 10)), 1)
            except (TypeError, ValueError):
                per_page = 10

            search_query = request.GET.get('search', '').strip()
            kingdom_filter = request.GET.get('kingdom', '').strip()
            sort_column = request.GET.get('sort_column', '').strip()
            sort_order = request.GET.get('sort_order', '').strip().lower()

            where_clauses = ["ss.NP_Id = %s"]
            query_params = [np_id]

            if kingdom_filter:
                where_clauses.append("o.Kingdom = %s")
                query_params.append(kingdom_filter)

            if search_query:
                search_value = f"%{search_query.lower()}%"
                where_clauses.append("""
                    (
                        LOWER(COALESCE(o.Organism_Id, '')) LIKE %s OR
                        LOWER(COALESCE(o.Organism_Name, '')) LIKE %s OR
                        LOWER(COALESCE(o.Level, '')) LIKE %s OR
                        LOWER(COALESCE(o.Kingdom, '')) LIKE %s OR
                        LOWER(COALESCE(o.Family, '')) LIKE %s OR
                        LOWER(COALESCE(ss.Collected_Database, '')) LIKE %s OR
                        LOWER(COALESCE(ss.Collected_Database_Id, '')) LIKE %s
                    )
                """)
                query_params.extend([search_value] * 7)

            where_sql = " AND ".join(where_clauses)

            sort_map = {
                'Organism_Id': 'o.Organism_Id',
                'Organism_Name': 'o.Organism_Name',
                'Level': 'o.Level',
                'Kingdom': 'o.Kingdom',
                'Family': 'o.Family',
                'Collected_Database': 'ss.Collected_Database'
            }
            order_by = sort_map.get(sort_column, 'ss.SS_Id')
            order_dir = 'DESC' if sort_order == 'desc' else 'ASC'

            cache_key = self._generate_cache_key(request, np_id)
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)

            from django.db import connection
            with connection.cursor() as cursor:
                # 计算总数
                cursor.execute(f"""
                    SELECT COUNT(*)
                    FROM nps_species_source ss
                    INNER JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id
                    WHERE {where_sql}
                """, query_params)
                total_count = cursor.fetchone()[0] or 0

                total_pages = (total_count + per_page - 1) // per_page if per_page > 0 else 1
                if page > total_pages and total_pages > 0:
                    page = total_pages

                offset = (page - 1) * per_page
                data_params = query_params + [per_page, offset]

                cursor.execute(f"""
                    SELECT 
                        o.Organism_Id,
                        o.Organism_Name,
                        o.Level,
                        o.Kingdom,
                        o.Family,
                        ss.Collected_Database,
                        ss.Collected_Database_Id
                    FROM nps_species_source ss
                    INNER JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id
                    WHERE {where_sql}
                    ORDER BY {order_by} {order_dir}
                    LIMIT %s OFFSET %s
                """, data_params)

                columns = [col[0] for col in cursor.description]
                species_rows = [dict(zip(columns, row)) for row in cursor.fetchall()]

            response = {
                'success': True,
                'data': {
                    'species': species_rows,
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages or 1
                    }
                }
            }

            cache_timeout = 21600 if not self._has_filters(request) else 1800  # 6h or 30m
            cache.set(cache_key, response, cache_timeout)

            return JsonResponse(response)
        except Exception as e:
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class CelllineCompoundsSummaryView(View):
    """
    Cellline Compounds Summary 数据 AJAX API 端点
    返回与指定 cellline 相关的天然产物数据、统计信息和分子重量数据
    支持分页：page 和 per_page 参数，默认 per_page=10
    """
    def _generate_cache_key(self, request, cellline_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'cellline_id={cellline_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'cellline_compounds_summary:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = ['mw_min', 'mw_max', 'search', 'q']
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, cellline_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, cellline_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取分子重量筛选参数
            mw_min = request.GET.get('mw_min')
            mw_max = request.GET.get('mw_max')
            search_query = request.GET.get('search') or request.GET.get('q')
            if search_query is not None:
                search_query = search_query.strip()
            
            # 获取cellline基本信息
            try:
                cellline = NpsTargetCellline.objects.get(Target_CellLine_Id=cellline_id)
            except NpsTargetCellline.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Cell line not found: {cellline_id}'
                }, status=404)
            
            # 获取与该cellline相关的天然产物信息
            from django.db import connection
            
            # 初始化变量
            natural_products = []
            np_stats = {}
            mw_stats = {}
            mw_values = []
            total_count = 0
            
            with connection.cursor() as cursor:
                # 构建基础查询条件
                where_conditions = ["td.Target_Id = %s"]
                query_params = [cellline_id]
                
                # 添加分子重量筛选条件
                if mw_min:
                    try:
                        mw_min_val = float(mw_min)
                        where_conditions.append("np.Molecular_Weight >= %s")
                        query_params.append(mw_min_val)
                    except (ValueError, TypeError):
                        pass
                
                if mw_max:
                    try:
                        mw_max_val = float(mw_max)
                        where_conditions.append("np.Molecular_Weight < %s")
                        query_params.append(mw_max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在 NP_Id 和 NP_Name 上模糊匹配）
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("(LOWER(np.NP_Id) LIKE %s OR LOWER(np.NP_Name) LIKE %s)")
                    query_params.extend([search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建只返回必要字段的查询（用于分页数据，提高性能）
                # 前端实际使用的字段：NP_Id, NP_Name, num_species, num_target, num_bioactivities
                paginated_query_base = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.NP_Name,
                        np.num_species,
                        np.num_target,
                        np.num_bioactivities
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {where_clause}
                    ORDER BY td.NP_Id
                """
                
                # 先获取总数（用于统计和分页）
                count_query = f"SELECT COUNT(*) FROM ({paginated_query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0]
                
                # 获取分页数据（只返回必要字段）
                offset = (page - 1) * per_page
                paginated_query = f"{paginated_query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                natural_products = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 为了计算统计信息（图表），需要获取所有数据的 Molecular_Weight（不考虑分子重量筛选）
                # 构建不包含分子重量筛选的查询条件
                stats_where_conditions = ["td.Target_Id = %s"]
                stats_query_params = [cellline_id]
                stats_where_clause = " AND ".join(stats_where_conditions)
                
                # 获取所有数据的 Molecular_Weight（用于图表统计）
                # 注意：应该获取每个 NP_Id 的 Molecular_Weight，而不是去重后的 Molecular_Weight
                # 这样才能确保柱状图统计的数量与总数统计一致
                mw_query = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.Molecular_Weight
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(mw_query, stats_query_params)
                all_natural_products_mw = [row[1] for row in cursor.fetchall() if row[1] is not None]
                
                # 查询所有数据的统计信息（不考虑分子重量筛选）
                stats_query = f"""
                    SELECT 
                        COUNT(*) as total_count,
                        COUNT(CASE WHEN np.Molecular_Weight IS NOT NULL AND np.Molecular_Weight != '' THEN 1 END) as with_molecular_weight,
                        COUNT(CASE WHEN np.canonical_smiles IS NOT NULL AND np.canonical_smiles != '' THEN 1 END) as with_smiles,
                        COUNT(CASE WHEN np.Standard_InChI IS NOT NULL AND np.Standard_InChI != '' THEN 1 END) as with_inchi
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(stats_query, stats_query_params)
                stats_row = cursor.fetchone()
                
                np_stats = {
                    'total_count': total_count,  # 使用筛选后的总数（考虑分子重量筛选）
                    'with_molecular_weight': stats_row[1] if stats_row else 0,
                    'with_smiles': stats_row[2] if stats_row else 0,
                    'with_inchi': stats_row[3] if stats_row else 0,
                }
                
                # 组织 Molecular Weight 直方图数据（基于所有数据，不考虑筛选）
                mw_values = []
                for mw in all_natural_products_mw:
                    if mw is not None and mw != '' and str(mw).lower() != 'none':
                        try:
                            mw_values.append(float(mw))
                        except (TypeError, ValueError):
                            continue
                mw_stats = {
                    'total_count': len(mw_values)
                }
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'natural_products': natural_products,
                    'np_stats': np_stats,
                    'mw_stats': mw_stats,
                    'mw_values': mw_values,
                    'cellline_id': cellline.Target_CellLine_Id,
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetCellline.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Cell line not found: {cellline_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class ProteinCompoundsSummaryView(View):
    """
    Protein Compounds Summary 数据 AJAX API 端点
    返回与指定 protein 相关的天然产物数据、统计信息和分子重量数据
    支持分页：page 和 per_page 参数，默认 per_page=10
    """
    def _generate_cache_key(self, request, protein_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'protein_id={protein_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'protein_compounds_summary:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = ['mw_min', 'mw_max', 'search', 'q']
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, protein_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, protein_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取分子重量筛选参数
            mw_min = request.GET.get('mw_min')
            mw_max = request.GET.get('mw_max')
            search_query = request.GET.get('search') or request.GET.get('q')
            if search_query is not None:
                search_query = search_query.strip()
            
            # 获取protein基本信息
            try:
                protein = NpsTargetProtein.objects.get(Target_Protein_Id=protein_id)
            except NpsTargetProtein.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Protein not found: {protein_id}'
                }, status=404)
            
            # 获取与该protein相关的天然产物信息
            from django.db import connection
            
            # 初始化变量
            natural_products = []
            np_stats = {}
            mw_stats = {}
            mw_values = []
            total_count = 0
            
            with connection.cursor() as cursor:
                # 构建基础查询条件（包含 Target_Type = 'PROTEIN'）
                where_conditions = ["td.Target_Id = %s", "td.Target_Type = 'PROTEIN'"]
                query_params = [protein_id]
                
                # 添加分子重量筛选条件
                if mw_min:
                    try:
                        mw_min_val = float(mw_min)
                        where_conditions.append("np.Molecular_Weight >= %s")
                        query_params.append(mw_min_val)
                    except (ValueError, TypeError):
                        pass
                
                if mw_max:
                    try:
                        mw_max_val = float(mw_max)
                        where_conditions.append("np.Molecular_Weight < %s")
                        query_params.append(mw_max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在 NP_Id 和 NP_Name 上模糊匹配）
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("(LOWER(np.NP_Id) LIKE %s OR LOWER(np.NP_Name) LIKE %s)")
                    query_params.extend([search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建只返回必要字段的查询（用于分页数据，提高性能）
                # 前端实际使用的字段：NP_Id, NP_Name, num_species, num_target, num_bioactivities
                paginated_query_base = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.NP_Name,
                        np.num_species,
                        np.num_target,
                        np.num_bioactivities
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {where_clause}
                    ORDER BY td.NP_Id
                """
                
                # 先获取总数（用于统计和分页）
                count_query = f"SELECT COUNT(*) FROM ({paginated_query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0]
                
                # 获取分页数据（只返回必要字段）
                offset = (page - 1) * per_page
                paginated_query = f"{paginated_query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                natural_products = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 为了计算统计信息（图表），需要获取所有数据的 Molecular_Weight（不考虑分子重量筛选）
                # 构建不包含分子重量筛选的查询条件
                stats_where_conditions = ["td.Target_Id = %s", "td.Target_Type = 'PROTEIN'"]
                stats_query_params = [protein_id]
                stats_where_clause = " AND ".join(stats_where_conditions)
                
                # 获取所有数据的 Molecular_Weight（用于图表统计）
                # 注意：应该获取每个 NP_Id 的 Molecular_Weight，而不是去重后的 Molecular_Weight
                # 这样才能确保柱状图统计的数量与总数统计一致
                mw_query = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.Molecular_Weight
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(mw_query, stats_query_params)
                all_natural_products_mw = [row[1] for row in cursor.fetchall() if row[1] is not None]
                
                # 查询所有数据的统计信息（不考虑分子重量筛选）
                stats_query = f"""
                    SELECT 
                        COUNT(*) as total_count,
                        COUNT(CASE WHEN np.Molecular_Weight IS NOT NULL AND np.Molecular_Weight != '' THEN 1 END) as with_molecular_weight,
                        COUNT(CASE WHEN np.canonical_smiles IS NOT NULL AND np.canonical_smiles != '' THEN 1 END) as with_smiles,
                        COUNT(CASE WHEN np.Standard_InChI IS NOT NULL AND np.Standard_InChI != '' THEN 1 END) as with_inchi
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(stats_query, stats_query_params)
                stats_row = cursor.fetchone()
                
                np_stats = {
                    'total_count': total_count,  # 使用筛选后的总数（考虑分子重量筛选）
                    'with_molecular_weight': stats_row[1] if stats_row else 0,
                    'with_smiles': stats_row[2] if stats_row else 0,
                    'with_inchi': stats_row[3] if stats_row else 0,
                }
                
                # 组织 Molecular Weight 直方图数据（基于所有数据，不考虑筛选）
                mw_values = []
                for mw in all_natural_products_mw:
                    if mw is not None and mw != '' and str(mw).lower() != 'none':
                        try:
                            mw_values.append(float(mw))
                        except (TypeError, ValueError):
                            continue
                mw_stats = {
                    'total_count': len(mw_values)
                }
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'natural_products': natural_products,
                    'np_stats': np_stats,
                    'mw_stats': mw_stats,
                    'mw_values': mw_values,
                    'protein_id': protein.Target_Protein_Id,
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetProtein.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Protein not found: {protein_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class TargetOrganismCompoundsSummaryView(View):
    """
    Target Organism Compounds Summary 数据 AJAX API 端点
    返回与指定 target organism 相关的天然产物数据、统计信息和分子重量数据
    支持分页：page 和 per_page 参数，默认 per_page=10
    """
    def _generate_cache_key(self, request, organism_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'organism_id={organism_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'target_organism_compounds_summary:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = ['mw_min', 'mw_max', 'search', 'q']
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, organism_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, organism_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取分子重量筛选参数
            mw_min = request.GET.get('mw_min')
            mw_max = request.GET.get('mw_max')
            search_query = request.GET.get('search') or request.GET.get('q')
            if search_query is not None:
                search_query = search_query.strip()
            
            # 获取organism基本信息
            try:
                organism = NpsTargetOrganism.objects.get(Target_Organism_Id=organism_id)
            except NpsTargetOrganism.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Target organism not found: {organism_id}'
                }, status=404)
            
            # 获取与该organism相关的天然产物信息
            from django.db import connection
            
            # 初始化变量
            natural_products = []
            np_stats = {}
            mw_stats = {}
            mw_values = []
            total_count = 0
            
            with connection.cursor() as cursor:
                # 构建基础查询条件
                where_conditions = ["td.Target_Id = %s", "td.Target_Type = 'ORGANISM'"]
                query_params = [organism_id]
                
                # 添加分子重量筛选条件
                if mw_min:
                    try:
                        mw_min_val = float(mw_min)
                        where_conditions.append("np.Molecular_Weight >= %s")
                        query_params.append(mw_min_val)
                    except (ValueError, TypeError):
                        pass
                
                if mw_max:
                    try:
                        mw_max_val = float(mw_max)
                        where_conditions.append("np.Molecular_Weight < %s")
                        query_params.append(mw_max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在 NP_Id 和 NP_Name 上模糊匹配）
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("(LOWER(np.NP_Id) LIKE %s OR LOWER(np.NP_Name) LIKE %s)")
                    query_params.extend([search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建只返回必要字段的查询（用于分页数据，提高性能）
                paginated_query_base = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.NP_Name,
                        np.num_species,
                        np.num_target,
                        np.num_bioactivities
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {where_clause}
                    ORDER BY td.NP_Id
                """
                
                # 先获取总数（用于统计和分页）
                count_query = f"SELECT COUNT(*) FROM ({paginated_query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0]
                
                # 获取分页数据（只返回必要字段）
                offset = (page - 1) * per_page
                paginated_query = f"{paginated_query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                natural_products = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 为了计算统计信息（图表），需要获取所有数据的 Molecular_Weight（不考虑分子重量筛选）
                stats_where_conditions = ["td.Target_Id = %s", "td.Target_Type = 'ORGANISM'"]
                stats_query_params = [organism_id]
                stats_where_clause = " AND ".join(stats_where_conditions)
                
                # 获取所有数据的 Molecular_Weight（用于图表统计）
                mw_query = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.Molecular_Weight
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(mw_query, stats_query_params)
                all_natural_products_mw = [row[1] for row in cursor.fetchall() if row[1] is not None]
                
                # 查询所有数据的统计信息（不考虑分子重量筛选）
                stats_query = f"""
                    SELECT 
                        COUNT(*) as total_count,
                        COUNT(CASE WHEN np.Molecular_Weight IS NOT NULL AND np.Molecular_Weight != '' THEN 1 END) as with_molecular_weight,
                        COUNT(CASE WHEN np.canonical_smiles IS NOT NULL AND np.canonical_smiles != '' THEN 1 END) as with_smiles,
                        COUNT(CASE WHEN np.Standard_InChI IS NOT NULL AND np.Standard_InChI != '' THEN 1 END) as with_inchi
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(stats_query, stats_query_params)
                stats_row = cursor.fetchone()
                
                np_stats = {
                    'total_count': total_count,  # 使用筛选后的总数（考虑分子重量筛选）
                    'with_molecular_weight': stats_row[1] if stats_row else 0,
                    'with_smiles': stats_row[2] if stats_row else 0,
                    'with_inchi': stats_row[3] if stats_row else 0,
                }
                
                # 组织 Molecular Weight 直方图数据（基于所有数据，不考虑筛选）
                mw_values = []
                for mw in all_natural_products_mw:
                    if mw is not None and mw != '' and str(mw).lower() != 'none':
                        try:
                            mw_values.append(float(mw))
                        except (TypeError, ValueError):
                            continue
                mw_stats = {
                    'total_count': len(mw_values)
                }
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'natural_products': natural_products,
                    'np_stats': np_stats,
                    'mw_stats': mw_stats,
                    'mw_values': mw_values,
                    'organism_id': organism.Target_Organism_Id,
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetOrganism.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Target organism not found: {organism_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class CelllineBioactivityDataView(View):
    """
    Cellline Bioactivity 数据 AJAX API 端点
    返回与指定 cellline 相关的生物活性数据
    支持分页、筛选和搜索
    """
    def _generate_cache_key(self, request, cellline_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'cellline_id={cellline_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'cellline_bioactivity_data:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = [
            'activity_type', 'activity_value_min', 'activity_value_max',
            'search', 'bioactivity', 'sort_column', 'sort_order'
        ]
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, cellline_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, cellline_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取筛选参数
            activity_type = request.GET.get('activity_type', '').strip()
            activity_value_min = request.GET.get('activity_value_min')
            activity_value_max = request.GET.get('activity_value_max')
            search_query = request.GET.get('search', '').strip()
            bioactivity_filter = request.GET.get('bioactivity', '').strip()
            
            # 获取排序参数
            sort_column = request.GET.get('sort_column', '').strip()
            sort_order = request.GET.get('sort_order', '').strip().lower()
            
            # 获取cellline基本信息
            try:
                cellline = NpsTargetCellline.objects.get(Target_CellLine_Id=cellline_id)
            except NpsTargetCellline.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Cell line not found: {cellline_id}'
                }, status=404)
            
            # 获取生物活性数据
            from django.db import connection
            
            with connection.cursor() as cursor:
                # 构建基础查询
                # 添加 Target_Type = 'CELL-LINE' 条件以与统计查询保持一致
                where_conditions = ["td.Target_Id = %s", "td.Target_Type = %s"]
                query_params = [cellline_id, 'CELL-LINE']
                
                # 添加 Activity Type 筛选
                if activity_type:
                    where_conditions.append("ad.Activity_Type = %s")
                    query_params.append(activity_type)
                
                # 添加 Bioactivity 精确筛选（优先于 search）
                if bioactivity_filter:
                    where_conditions.append("ad.Bioactivity = %s")
                    query_params.append(bioactivity_filter)
                
                # 添加 Activity Value 范围筛选
                if activity_value_min:
                    try:
                        min_val = float(activity_value_min)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) >= %s")
                        query_params.append(min_val)
                    except (ValueError, TypeError):
                        pass
                
                if activity_value_max:
                    try:
                        max_val = float(activity_value_max)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) <= %s")
                        query_params.append(max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在多个字段上模糊匹配）
                # 搜索所有表格显示的字段，确保可以搜索表格中的所有内容
                # 搜索可以与 bioactivity 筛选同时使用
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("""
                        (LOWER(COALESCE(td.NP_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Bioactivity, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Organism_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Relation, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Value, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Unit, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Assay_Description, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference, '')) LIKE %s)
                    """)
                    query_params.extend([search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建查询
                query_base = f"""
                    SELECT DISTINCT
                        td.NP_Id,
                        ad.Bioactivity,
                        td.Target_Id,
                        td.Target_Name,
                        td.Target_Organism_Name,
                        ad.Activity_Type,
                        ad.Activity_Relation,
                        ad.Activity_Value,
                        ad.Activity_Unit,
                        ad.Activity_Value_original,
                        ad.Activity_Unit_original,
                        ad.Assay_Description,
                        ad.Reference_Type,
                        ad.Reference
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE {where_clause}
                """
                
                # 构建排序子句
                order_by_clauses = []
                
                # 如果指定了排序列，使用指定的排序
                if sort_column and sort_order in ['asc', 'desc']:
                    # 验证排序列名，防止SQL注入
                    valid_columns = {
                        'NP_Id': 'td.NP_Id',
                        'Bioactivity': 'ad.Bioactivity',
                        'Target_Id': 'td.Target_Id',
                        'Target_Name': 'td.Target_Name',
                        'Target_Organism_Name': 'td.Target_Organism_Name',
                        'Activity_Type': 'ad.Activity_Type',
                        'Activity_Relation': 'ad.Activity_Relation',
                        'Activity_Value': 'CAST(ad.Activity_Value AS DECIMAL(20,10))',
                        'Activity_Unit': 'ad.Activity_Unit',
                        'Activity_Value_original': 'CAST(ad.Activity_Value_original AS DECIMAL(20,10))',
                        'Activity_Unit_original': 'ad.Activity_Unit_original',
                        'Assay_Description': 'ad.Assay_Description',
                        'Reference_Type': 'ad.Reference_Type'
                    }
                    
                    if sort_column in valid_columns:
                        order_by_clauses.append(f"{valid_columns[sort_column]} {sort_order.upper()}")
                else:
                    # 默认排序：Bioactivity不为空且数据较全的排在前面
                    order_by_clauses.extend([
                        "CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 0 ELSE 1 END ASC",
                        "(CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Type IS NOT NULL AND ad.Activity_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Value IS NOT NULL AND ad.Activity_Value != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Unit IS NOT NULL AND ad.Activity_Unit != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Assay_Description IS NOT NULL AND ad.Assay_Description != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference_Type IS NOT NULL AND ad.Reference_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference IS NOT NULL AND ad.Reference != '' THEN 1 ELSE 0 END) DESC",
                        "ad.Bioactivity ASC",
                        "CAST(ad.Activity_Value AS DECIMAL(20,10)) ASC"
                    ])
                
                query_base = f"{query_base} ORDER BY {', '.join(order_by_clauses)}"
                
                # 获取总数
                count_query = f"SELECT COUNT(*) FROM ({query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0] or 0
                
                # 获取分页数据
                offset = (page - 1) * per_page
                paginated_query = f"{query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                bioactivities = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 获取所有 Activity Type 选项（用于下拉框）
                # 添加 Target_Type = 'CELL-LINE' 条件以与统计查询保持一致
                activity_types_query = """
                    SELECT DISTINCT ad.Activity_Type
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE td.Target_Id = %s AND td.Target_Type = %s AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                    ORDER BY ad.Activity_Type
                """
                cursor.execute(activity_types_query, [cellline_id, 'CELL-LINE'])
                activity_types = [row[0] for row in cursor.fetchall()]
                
                # 获取所有 Bioactivity 选项（用于下拉框）
                # 添加 Target_Type = 'CELL-LINE' 条件以与统计查询保持一致
                bioactivity_list_query = """
                    SELECT DISTINCT ad.Bioactivity
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE td.Target_Id = %s AND td.Target_Type = %s AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                    ORDER BY ad.Bioactivity
                """
                cursor.execute(bioactivity_list_query, [cellline_id, 'CELL-LINE'])
                bioactivity_list = [row[0] for row in cursor.fetchall()]
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'bioactivities': bioactivities,
                    'activity_types': activity_types,
                    'bioactivity_list': bioactivity_list,  # 用于下拉框的 Bioactivity 列表
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetCellline.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Cell line not found: {cellline_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class TargetOrganismBioactivityDataView(View):
    """
    Target Organism Bioactivity 数据 AJAX API 端点
    返回与指定 target organism 相关的生物活性数据
    支持分页、筛选和搜索
    """
    def _generate_cache_key(self, request, organism_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'organism_id={organism_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'target_organism_bioactivity_data:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = [
            'activity_type', 'activity_value_min', 'activity_value_max',
            'search', 'bioactivity', 'sort_column', 'sort_order'
        ]
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, organism_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, organism_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取筛选参数
            activity_type = request.GET.get('activity_type', '').strip()
            activity_value_min = request.GET.get('activity_value_min')
            activity_value_max = request.GET.get('activity_value_max')
            search_query = request.GET.get('search', '').strip()
            bioactivity_filter = request.GET.get('bioactivity', '').strip()
            
            # 获取排序参数
            sort_column = request.GET.get('sort_column', '').strip()
            sort_order = request.GET.get('sort_order', '').strip().lower()
            
            # 获取target organism基本信息
            try:
                organism = NpsTargetOrganism.objects.get(Target_Organism_Id=organism_id)
            except NpsTargetOrganism.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Target organism not found: {organism_id}'
                }, status=404)
            
            # 获取生物活性数据
            from django.db import connection
            
            with connection.cursor() as cursor:
                # 构建基础查询
                where_conditions = ["td.Target_Id = %s", "td.Target_Type = 'ORGANISM'"]
                query_params = [organism_id]
                
                # 添加 Activity Type 筛选
                if activity_type:
                    where_conditions.append("ad.Activity_Type = %s")
                    query_params.append(activity_type)
                
                # 添加 Bioactivity 精确筛选（优先于 search）
                if bioactivity_filter:
                    where_conditions.append("ad.Bioactivity = %s")
                    query_params.append(bioactivity_filter)
                
                # 添加 Activity Value 范围筛选
                if activity_value_min:
                    try:
                        min_val = float(activity_value_min)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) >= %s")
                        query_params.append(min_val)
                    except (ValueError, TypeError):
                        pass
                
                if activity_value_max:
                    try:
                        max_val = float(activity_value_max)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) <= %s")
                        query_params.append(max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在多个字段上模糊匹配）
                # 搜索所有表格显示的字段，确保可以搜索表格中的所有内容
                # 搜索可以与 bioactivity 筛选同时使用
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("""
                        (LOWER(COALESCE(td.NP_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Bioactivity, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Organism_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Relation, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Value, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Unit, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Assay_Description, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference, '')) LIKE %s)
                    """)
                    query_params.extend([search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建查询
                query_base = f"""
                    SELECT DISTINCT
                        td.NP_Id,
                        ad.Bioactivity,
                        td.Target_Id,
                        td.Target_Name,
                        td.Target_Organism_Name,
                        ad.Activity_Type,
                        ad.Activity_Relation,
                        ad.Activity_Value,
                        ad.Activity_Unit,
                        ad.Activity_Value_original,
                        ad.Activity_Unit_original,
                        ad.Assay_Description,
                        ad.Reference_Type,
                        ad.Reference
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE {where_clause}
                """
                
                # 构建排序子句
                order_by_clauses = []
                
                # 如果指定了排序列，使用指定的排序
                if sort_column and sort_order in ['asc', 'desc']:
                    # 验证排序列名，防止SQL注入
                    valid_columns = {
                        'NP_Id': 'td.NP_Id',
                        'Bioactivity': 'ad.Bioactivity',
                        'Target_Id': 'td.Target_Id',
                        'Target_Name': 'td.Target_Name',
                        'Target_Organism_Name': 'td.Target_Organism_Name',
                        'Activity_Type': 'ad.Activity_Type',
                        'Activity_Relation': 'ad.Activity_Relation',
                        'Activity_Value': 'CAST(ad.Activity_Value AS DECIMAL(20,10))',
                        'Activity_Unit': 'ad.Activity_Unit',
                        'Assay_Description': 'ad.Assay_Description',
                        'Reference_Type': 'ad.Reference_Type'
                    }
                    
                    if sort_column in valid_columns:
                        order_by_clauses.append(f"{valid_columns[sort_column]} {sort_order.upper()}")
                else:
                    # 默认排序：Bioactivity不为空且数据较全的排在前面
                    order_by_clauses.extend([
                        "CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 0 ELSE 1 END ASC",
                        "(CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Type IS NOT NULL AND ad.Activity_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Value IS NOT NULL AND ad.Activity_Value != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Unit IS NOT NULL AND ad.Activity_Unit != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Assay_Description IS NOT NULL AND ad.Assay_Description != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference_Type IS NOT NULL AND ad.Reference_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference IS NOT NULL AND ad.Reference != '' THEN 1 ELSE 0 END) DESC",
                        "ad.Bioactivity ASC",
                        "CAST(ad.Activity_Value AS DECIMAL(20,10)) ASC"
                    ])
                
                query_base = f"{query_base} ORDER BY {', '.join(order_by_clauses)}"
                
                # 获取总数
                count_query = f"SELECT COUNT(*) FROM ({query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0] or 0
                
                # 获取分页数据
                offset = (page - 1) * per_page
                paginated_query = f"{query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                bioactivities = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 获取所有 Activity Type 选项（用于下拉框）
                activity_types_query = """
                    SELECT DISTINCT ad.Activity_Type
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE td.Target_Id = %s AND td.Target_Type = 'ORGANISM' AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                    ORDER BY ad.Activity_Type
                """
                cursor.execute(activity_types_query, [organism_id])
                activity_types = [row[0] for row in cursor.fetchall()]
                
                # 获取所有 Bioactivity 选项（用于下拉框）
                bioactivity_list_query = """
                    SELECT DISTINCT ad.Bioactivity
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE td.Target_Id = %s AND td.Target_Type = 'ORGANISM' AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                    ORDER BY ad.Bioactivity
                """
                cursor.execute(bioactivity_list_query, [organism_id])
                bioactivity_list = [row[0] for row in cursor.fetchall()]
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'bioactivities': bioactivities,
                    'activity_types': activity_types,
                    'bioactivity_list': bioactivity_list,  # 用于下拉框的 Bioactivity 列表
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetOrganism.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Target organism not found: {organism_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class ProteinBioactivityDataView(View):
    """
    Protein Bioactivity 数据 AJAX API 端点
    返回与指定 protein 相关的生物活性数据
    支持分页、筛选和搜索
    """
    def _generate_cache_key(self, request, protein_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'protein_id={protein_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'protein_bioactivity_data:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = [
            'activity_type', 'activity_value_min', 'activity_value_max',
            'search', 'bioactivity', 'sort_column', 'sort_order'
        ]
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, protein_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, protein_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取筛选参数
            activity_type = request.GET.get('activity_type', '').strip()
            activity_value_min = request.GET.get('activity_value_min')
            activity_value_max = request.GET.get('activity_value_max')
            search_query = request.GET.get('search', '').strip()
            bioactivity_filter = request.GET.get('bioactivity', '').strip()
            
            # 获取排序参数
            sort_column = request.GET.get('sort_column', '').strip()
            sort_order = request.GET.get('sort_order', '').strip().lower()
            
            # 获取protein基本信息
            try:
                protein = NpsTargetProtein.objects.get(Target_Protein_Id=protein_id)
            except NpsTargetProtein.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Target protein not found: {protein_id}'
                }, status=404)
            
            # 获取生物活性数据
            from django.db import connection
            
            with connection.cursor() as cursor:
                # 构建基础查询
                where_conditions = ["td.Target_Id = %s", "td.Target_Type = 'PROTEIN'"]
                query_params = [protein_id]
                
                # 添加 Activity Type 筛选
                if activity_type:
                    where_conditions.append("ad.Activity_Type = %s")
                    query_params.append(activity_type)
                
                # 添加 Bioactivity 精确筛选（优先于 search）
                if bioactivity_filter:
                    where_conditions.append("ad.Bioactivity = %s")
                    query_params.append(bioactivity_filter)
                
                # 添加 Activity Value 范围筛选
                if activity_value_min:
                    try:
                        min_val = float(activity_value_min)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) >= %s")
                        query_params.append(min_val)
                    except (ValueError, TypeError):
                        pass
                
                if activity_value_max:
                    try:
                        max_val = float(activity_value_max)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) <= %s")
                        query_params.append(max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在多个字段上模糊匹配）
                # 搜索所有表格显示的字段，确保可以搜索表格中的所有内容
                # 搜索可以与 bioactivity 筛选同时使用
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("""
                        (LOWER(COALESCE(td.NP_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Bioactivity, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Organism_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Relation, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Value, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Unit, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Assay_Description, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference, '')) LIKE %s)
                    """)
                    query_params.extend([search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建查询
                query_base = f"""
                    SELECT DISTINCT
                        td.NP_Id,
                        ad.Bioactivity,
                        td.Target_Id,
                        td.Target_Name,
                        td.Target_Organism_Name,
                        ad.Activity_Type,
                        ad.Activity_Relation,
                        ad.Activity_Value,
                        ad.Activity_Unit,
                        ad.Activity_Value_original,
                        ad.Activity_Unit_original,
                        ad.Assay_Description,
                        ad.Reference_Type,
                        ad.Reference
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE {where_clause}
                """
                
                # 构建排序子句
                order_by_clauses = []
                
                # 如果指定了排序列，使用指定的排序
                if sort_column and sort_order in ['asc', 'desc']:
                    # 验证排序列名，防止SQL注入
                    valid_columns = {
                        'NP_Id': 'td.NP_Id',
                        'Bioactivity': 'ad.Bioactivity',
                        'Target_Id': 'td.Target_Id',
                        'Target_Name': 'td.Target_Name',
                        'Target_Organism_Name': 'td.Target_Organism_Name',
                        'Activity_Type': 'ad.Activity_Type',
                        'Activity_Relation': 'ad.Activity_Relation',
                        'Activity_Value': 'CAST(ad.Activity_Value AS DECIMAL(20,10))',
                        'Activity_Unit': 'ad.Activity_Unit',
                        'Assay_Description': 'ad.Assay_Description',
                        'Reference_Type': 'ad.Reference_Type'
                    }
                    
                    if sort_column in valid_columns:
                        order_by_clauses.append(f"{valid_columns[sort_column]} {sort_order.upper()}")
                else:
                    # 默认排序：Bioactivity不为空且数据较全的排在前面
                    order_by_clauses.extend([
                        "CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 0 ELSE 1 END ASC",
                        "(CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Type IS NOT NULL AND ad.Activity_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Value IS NOT NULL AND ad.Activity_Value != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Unit IS NOT NULL AND ad.Activity_Unit != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Assay_Description IS NOT NULL AND ad.Assay_Description != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference_Type IS NOT NULL AND ad.Reference_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference IS NOT NULL AND ad.Reference != '' THEN 1 ELSE 0 END) DESC",
                        "ad.Bioactivity ASC",
                        "CAST(ad.Activity_Value AS DECIMAL(20,10)) ASC"
                    ])
                
                query_base = f"{query_base} ORDER BY {', '.join(order_by_clauses)}"
                
                # 获取总数
                count_query = f"SELECT COUNT(*) FROM ({query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0] or 0
                
                # 获取分页数据
                offset = (page - 1) * per_page
                paginated_query = f"{query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                bioactivities = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 获取所有 Activity Type 选项（用于下拉框）
                activity_types_query = """
                    SELECT DISTINCT ad.Activity_Type
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE td.Target_Id = %s AND td.Target_Type = 'PROTEIN' AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                    ORDER BY ad.Activity_Type
                """
                cursor.execute(activity_types_query, [protein_id])
                activity_types = [row[0] for row in cursor.fetchall()]
                
                # 获取所有 Bioactivity 选项（用于下拉框）
                bioactivity_list_query = """
                    SELECT DISTINCT ad.Bioactivity
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE td.Target_Id = %s AND td.Target_Type = 'PROTEIN' AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                    ORDER BY ad.Bioactivity
                """
                cursor.execute(bioactivity_list_query, [protein_id])
                bioactivity_list = [row[0] for row in cursor.fetchall()]
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'bioactivities': bioactivities,
                    'activity_types': activity_types,
                    'bioactivity_list': bioactivity_list,  # 用于下拉框的 Bioactivity 列表
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetProtein.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Target protein not found: {protein_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class OtherBioactivityDataView(View):
    """
    Other Bioactivity 数据 AJAX API 端点
    返回与指定 other target 相关的生物活性数据
    支持分页、筛选和搜索
    """
    def _generate_cache_key(self, request, other_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'other_id={other_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'other_bioactivity_data:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = [
            'activity_type', 'activity_value_min', 'activity_value_max',
            'search', 'bioactivity', 'sort_column', 'sort_order'
        ]
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, other_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, other_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取筛选参数
            activity_type = request.GET.get('activity_type', '').strip()
            activity_value_min = request.GET.get('activity_value_min')
            activity_value_max = request.GET.get('activity_value_max')
            search_query = request.GET.get('search', '').strip()
            bioactivity_filter = request.GET.get('bioactivity', '').strip()
            
            # 获取排序参数
            sort_column = request.GET.get('sort_column', '').strip()
            sort_order = request.GET.get('sort_order', '').strip().lower()
            
            # 获取other target基本信息
            try:
                other_target = NpsTargetOther.objects.get(Target_Other_Id=other_id)
            except NpsTargetOther.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Target other not found: {other_id}'
                }, status=404)
            
            # 获取生物活性数据
            from django.db import connection
            
            with connection.cursor() as cursor:
                # 对于 other target，我们需要检查 nps_target_other 表中该 target 的实际 Target_Type
                # 因为 other target 的 Target_Type 可能是 'ADMET', 'PHENOTYPE', 'SMALL MOLECULE' 等，而不是固定的 'OTHER'
                # 解决方案：先获取该 target 在 nps_target_other 表中的 Target_Type，如果存在则使用它
                actual_target_type = None
                if other_target.Target_Type:
                    actual_target_type = other_target.Target_Type
                else:
                    # 如果没有 Target_Type，尝试从 nps_target_data 中获取最常见的 Target_Type
                    cursor.execute("""
                        SELECT Target_Type, COUNT(*) as cnt
                        FROM nps_target_data
                        WHERE Target_Id = %s
                        GROUP BY Target_Type
                        ORDER BY cnt DESC
                        LIMIT 1
                    """, [other_id])
                    result = cursor.fetchone()
                    if result:
                        actual_target_type = result[0]
                
                # 构建基础查询
                # 如果找到了实际的 Target_Type，使用它；否则使用 'OTHER' 作为后备
                if actual_target_type:
                    where_conditions = ["td.Target_Id = %s", "td.Target_Type = %s"]
                    query_params = [other_id, actual_target_type]
                else:
                    # 如果没有找到 Target_Type，使用 Target_Id 匹配（匹配所有类型）
                    where_conditions = ["td.Target_Id = %s"]
                    query_params = [other_id]
                
                # 添加 Activity Type 筛选
                if activity_type:
                    where_conditions.append("ad.Activity_Type = %s")
                    query_params.append(activity_type)
                
                # 添加 Bioactivity 精确筛选（优先于 search）
                if bioactivity_filter:
                    where_conditions.append("ad.Bioactivity = %s")
                    query_params.append(bioactivity_filter)
                
                # 添加 Activity Value 范围筛选
                if activity_value_min:
                    try:
                        min_val = float(activity_value_min)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) >= %s")
                        query_params.append(min_val)
                    except (ValueError, TypeError):
                        pass
                
                if activity_value_max:
                    try:
                        max_val = float(activity_value_max)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) <= %s")
                        query_params.append(max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在多个字段上模糊匹配）
                # 搜索所有表格显示的字段，确保可以搜索表格中的所有内容
                # 搜索可以与 bioactivity 筛选同时使用
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("""
                        (LOWER(COALESCE(td.NP_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Bioactivity, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Id, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(td.Target_Organism_Name, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Relation, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Value, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Activity_Unit, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Assay_Description, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference_Type, '')) LIKE %s OR 
                         LOWER(COALESCE(ad.Reference, '')) LIKE %s)
                    """)
                    query_params.extend([search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value, search_value, search_value, search_value, 
                                       search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建查询
                query_base = f"""
                    SELECT DISTINCT
                        td.NP_Id,
                        ad.Bioactivity,
                        td.Target_Id,
                        td.Target_Name,
                        td.Target_Organism_Name,
                        ad.Activity_Type,
                        ad.Activity_Relation,
                        ad.Activity_Value,
                        ad.Activity_Unit,
                        ad.Activity_Value_original,
                        ad.Activity_Unit_original,
                        ad.Assay_Description,
                        ad.Reference_Type,
                        ad.Reference
                    FROM nps_target_data td
                    JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                    WHERE {where_clause}
                """
                
                # 构建排序子句
                order_by_clauses = []
                
                # 如果指定了排序列，使用指定的排序
                if sort_column and sort_order in ['asc', 'desc']:
                    # 验证排序列名，防止SQL注入
                    valid_columns = {
                        'NP_Id': 'td.NP_Id',
                        'Bioactivity': 'ad.Bioactivity',
                        'Target_Id': 'td.Target_Id',
                        'Target_Name': 'td.Target_Name',
                        'Target_Organism_Name': 'td.Target_Organism_Name',
                        'Activity_Type': 'ad.Activity_Type',
                        'Activity_Relation': 'ad.Activity_Relation',
                        'Activity_Value': 'CAST(ad.Activity_Value AS DECIMAL(20,10))',
                        'Activity_Unit': 'ad.Activity_Unit',
                        'Assay_Description': 'ad.Assay_Description',
                        'Reference_Type': 'ad.Reference_Type'
                    }
                    
                    if sort_column in valid_columns:
                        order_by_clauses.append(f"{valid_columns[sort_column]} {sort_order.upper()}")
                else:
                    # 默认排序：Bioactivity不为空且数据较全的排在前面
                    order_by_clauses.extend([
                        "CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 0 ELSE 1 END ASC",
                        "(CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Type IS NOT NULL AND ad.Activity_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Value IS NOT NULL AND ad.Activity_Value != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Unit IS NOT NULL AND ad.Activity_Unit != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Assay_Description IS NOT NULL AND ad.Assay_Description != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference_Type IS NOT NULL AND ad.Reference_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference IS NOT NULL AND ad.Reference != '' THEN 1 ELSE 0 END) DESC",
                        "ad.Bioactivity ASC",
                        "CAST(ad.Activity_Value AS DECIMAL(20,10)) ASC"
                    ])
                
                query_base = f"{query_base} ORDER BY {', '.join(order_by_clauses)}"
                
                # 获取总数
                count_query = f"SELECT COUNT(*) FROM ({query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0] or 0
                
                # 获取分页数据
                offset = (page - 1) * per_page
                paginated_query = f"{query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                bioactivities = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 获取所有 Activity Type 选项（用于下拉框）
                if actual_target_type:
                    activity_types_query = """
                        SELECT DISTINCT ad.Activity_Type
                        FROM nps_target_data td
                        JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                        WHERE td.Target_Id = %s AND td.Target_Type = %s AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                        ORDER BY ad.Activity_Type
                    """
                    cursor.execute(activity_types_query, [other_id, actual_target_type])
                else:
                    activity_types_query = """
                        SELECT DISTINCT ad.Activity_Type
                        FROM nps_target_data td
                        JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                        WHERE td.Target_Id = %s AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                        ORDER BY ad.Activity_Type
                    """
                    cursor.execute(activity_types_query, [other_id])
                activity_types = [row[0] for row in cursor.fetchall()]
                
                # 获取所有 Bioactivity 选项（用于下拉框）
                if actual_target_type:
                    bioactivity_list_query = """
                        SELECT DISTINCT ad.Bioactivity
                        FROM nps_target_data td
                        JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                        WHERE td.Target_Id = %s AND td.Target_Type = %s AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                        ORDER BY ad.Bioactivity
                    """
                    cursor.execute(bioactivity_list_query, [other_id, actual_target_type])
                else:
                    bioactivity_list_query = """
                        SELECT DISTINCT ad.Bioactivity
                        FROM nps_target_data td
                        JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                        WHERE td.Target_Id = %s AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                        ORDER BY ad.Bioactivity
                    """
                    cursor.execute(bioactivity_list_query, [other_id])
                bioactivity_list = [row[0] for row in cursor.fetchall()]
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'bioactivities': bioactivities,
                    'activity_types': activity_types,
                    'bioactivity_list': bioactivity_list,  # 用于下拉框的 Bioactivity 列表
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetOther.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Target other not found: {other_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class OtherCompoundsSummaryView(View):
    """
    Other Compounds Summary 数据 AJAX API 端点
    返回与指定 other target 相关的天然产物数据、统计信息和分子重量数据
    支持分页：page 和 per_page 参数，默认 per_page=10
    """
    def _generate_cache_key(self, request, other_id):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = [f'other_id={other_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'other_compounds_summary:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        filter_params = ['mw_min', 'mw_max', 'search', 'q']
        
        for param in filter_params:
            if request.GET.get(param):
                return True
        
        return False
    
    def get(self, request, other_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request, other_id)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            # 获取分子重量筛选参数
            mw_min = request.GET.get('mw_min')
            mw_max = request.GET.get('mw_max')
            search_query = request.GET.get('search') or request.GET.get('q')
            if search_query is not None:
                search_query = search_query.strip()
            
            # 获取other target基本信息
            try:
                other_target = NpsTargetOther.objects.get(Target_Other_Id=other_id)
            except NpsTargetOther.DoesNotExist:
                return JsonResponse({
                    'success': False,
                    'error': f'Other target not found: {other_id}'
                }, status=404)
            
            # 确定实际的 Target_Type（类似 OtherBioactivityDataView 的逻辑）
            actual_target_type = other_target.Target_Type
            if not actual_target_type:
                # 如果 NpsTargetOther 中没有 Target_Type，则从 nps_target_data 中获取最常见的
                from django.db import connection
                with connection.cursor() as cursor:
                    cursor.execute("""
                        SELECT Target_Type FROM nps_target_data 
                        WHERE Target_Id = %s AND Target_Type IS NOT NULL AND Target_Type != ''
                        GROUP BY Target_Type ORDER BY COUNT(*) DESC LIMIT 1
                    """, [other_id])
                    result = cursor.fetchone()
                    actual_target_type = result[0] if result else None
            
            # 获取与该other target相关的天然产物信息
            from django.db import connection
            
            # 初始化变量
            natural_products = []
            np_stats = {}
            mw_stats = {}
            mw_values = []
            total_count = 0
            
            with connection.cursor() as cursor:
                # 构建基础查询条件
                if actual_target_type:
                    where_conditions = ["td.Target_Id = %s", "td.Target_Type = %s"]
                    query_params = [other_id, actual_target_type]
                else:
                    where_conditions = ["td.Target_Id = %s"]
                    query_params = [other_id]
                
                # 添加分子重量筛选条件
                if mw_min:
                    try:
                        mw_min_val = float(mw_min)
                        where_conditions.append("np.Molecular_Weight >= %s")
                        query_params.append(mw_min_val)
                    except (ValueError, TypeError):
                        pass
                
                if mw_max:
                    try:
                        mw_max_val = float(mw_max)
                        where_conditions.append("np.Molecular_Weight < %s")
                        query_params.append(mw_max_val)
                    except (ValueError, TypeError):
                        pass
                
                # 添加搜索条件（在 NP_Id 和 NP_Name 上模糊匹配）
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("(LOWER(np.NP_Id) LIKE %s OR LOWER(np.NP_Name) LIKE %s)")
                    query_params.extend([search_value, search_value])
                
                where_clause = " AND ".join(where_conditions)
                
                # 构建只返回必要字段的查询（用于分页数据，提高性能）
                paginated_query_base = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.NP_Name,
                        np.num_species,
                        np.num_target,
                        np.num_bioactivities
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {where_clause}
                    ORDER BY td.NP_Id
                """
                
                # 先获取总数（用于统计和分页）
                count_query = f"SELECT COUNT(*) FROM ({paginated_query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0]
                
                # 获取分页数据（只返回必要字段）
                offset = (page - 1) * per_page
                paginated_query = f"{paginated_query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                # 将查询结果转换为字典列表
                columns = [col[0] for col in cursor.description]
                natural_products = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                # 为了计算统计信息（图表），需要获取所有数据的 Molecular_Weight（不考虑分子重量筛选）
                stats_where_conditions = [f"td.Target_Id = %s"]
                stats_query_params = [other_id]
                if actual_target_type:
                    stats_where_conditions.append("td.Target_Type = %s")
                    stats_query_params.append(actual_target_type)
                stats_where_clause = " AND ".join(stats_where_conditions)
                
                # 获取所有数据的 Molecular_Weight（用于图表统计）
                mw_query = f"""
                    SELECT DISTINCT 
                        td.NP_Id,
                        np.Molecular_Weight
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(mw_query, stats_query_params)
                all_natural_products_mw = [row[1] for row in cursor.fetchall() if row[1] is not None]
                
                # 查询所有数据的统计信息（不考虑分子重量筛选）
                stats_query = f"""
                    SELECT 
                        COUNT(*) as total_count,
                        COUNT(CASE WHEN np.Molecular_Weight IS NOT NULL AND np.Molecular_Weight != '' THEN 1 END) as with_molecular_weight,
                        COUNT(CASE WHEN np.canonical_smiles IS NOT NULL AND np.canonical_smiles != '' THEN 1 END) as with_smiles,
                        COUNT(CASE WHEN np.Standard_InChI IS NOT NULL AND np.Standard_InChI != '' THEN 1 END) as with_inchi
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE {stats_where_clause}
                """
                
                cursor.execute(stats_query, stats_query_params)
                stats_row = cursor.fetchone()
                
                np_stats = {
                    'total_count': total_count,  # 使用筛选后的总数（考虑分子重量筛选）
                    'with_molecular_weight': stats_row[1] if stats_row else 0,
                    'with_smiles': stats_row[2] if stats_row else 0,
                    'with_inchi': stats_row[3] if stats_row else 0,
                }
                
                # 组织 Molecular Weight 直方图数据（基于所有数据，不考虑筛选）
                mw_values = []
                for mw in all_natural_products_mw:
                    if mw is not None and mw != '' and str(mw).lower() != 'none':
                        try:
                            mw_values.append(float(mw))
                        except (TypeError, ValueError):
                            continue
                mw_stats = {
                    'total_count': len(mw_values)
                }
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            # 准备响应数据
            response_data = {
                'success': True,
                'data': {
                    'natural_products': natural_products,
                    'np_stats': np_stats,
                    'mw_stats': mw_stats,
                    'mw_values': mw_values,
                    'other_id': other_target.Target_Other_Id,
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages,
                    }
                }
            }
            
            # 确定缓存超时时间：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, response_data, cache_timeout)
            
            # 返回 JSON 响应
            return JsonResponse(response_data)
            
        except NpsTargetOther.DoesNotExist:
            return JsonResponse({
                'success': False,
                'error': f'Other target not found: {other_id}'
            }, status=404)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class CompoundBioactivityDataView(View):
    """
    Compound Bioactivity 数据 AJAX API 端点
    返回指定化合物的生物活性数据，支持分页、筛选和排序
    """
    def _generate_cache_key(self, request, np_id):
        import hashlib
        params = [f'np_id={np_id}']
        for key in sorted(request.GET.keys()):
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                params.append(f"{key}={','.join(sorted(values))}")
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'compound_bioactivity_data:{cache_key_hash}'
    
    def _has_filters(self, request):
        filter_params = [
            'activity_type', 'target_type', 'activity_value_min', 'activity_value_max',
            'search', 'bioactivity', 'sort_column', 'sort_order'
        ]
        return any(request.GET.get(param) for param in filter_params)
    
    def get(self, request, np_id):
        try:
            # 先检查化合物是否存在，避免不必要的查询
            if not NpsPhysiChemProperties.objects.filter(NP_Id=np_id).exists():
                return JsonResponse({
                    'success': False,
                    'error': f'Compound not found: {np_id}'
                }, status=404)
            
            cache_key = self._generate_cache_key(request, np_id)
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 10))
            
            activity_type = request.GET.get('activity_type', '').strip()
            target_type = request.GET.get('target_type', '').strip()
            activity_value_min = request.GET.get('activity_value_min')
            activity_value_max = request.GET.get('activity_value_max')
            search_query = request.GET.get('search', '').strip()
            bioactivity_filter = request.GET.get('bioactivity', '').strip()
            
            sort_column = request.GET.get('sort_column', '').strip()
            sort_order = request.GET.get('sort_order', '').strip().lower()
            
            from django.db import connection
            with connection.cursor() as cursor:
                where_conditions = ["td.NP_Id = %s"]
                query_params = [np_id]
                
                if activity_type:
                    where_conditions.append("ad.Activity_Type = %s")
                    query_params.append(activity_type)
                
                if target_type:
                    where_conditions.append("td.Target_Type = %s")
                    query_params.append(target_type)
                
                if bioactivity_filter:
                    where_conditions.append("ad.Bioactivity = %s")
                    query_params.append(bioactivity_filter)
                
                if activity_value_min:
                    try:
                        min_val = float(activity_value_min)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) >= %s")
                        query_params.append(min_val)
                    except (ValueError, TypeError):
                        pass
                
                if activity_value_max:
                    try:
                        max_val = float(activity_value_max)
                        where_conditions.append("CAST(ad.Activity_Value AS FLOAT) <= %s")
                        query_params.append(max_val)
                    except (ValueError, TypeError):
                        pass
                
                if search_query:
                    search_value = f"%{search_query.lower()}%"
                    where_conditions.append("""
                        (LOWER(COALESCE(ad.Bioactivity, '')) LIKE %s OR
                         LOWER(COALESCE(td.Target_Id, '')) LIKE %s OR
                         LOWER(COALESCE(td.Target_Type, '')) LIKE %s OR
                         LOWER(COALESCE(td.Target_Name, '')) LIKE %s OR
                         LOWER(COALESCE(td.Target_Organism_Name, '')) LIKE %s OR
                         LOWER(COALESCE(ad.Activity_Type, '')) LIKE %s OR
                         LOWER(COALESCE(ad.Activity_Relation, '')) LIKE %s OR
                         LOWER(COALESCE(ad.Activity_Value, '')) LIKE %s OR
                         LOWER(COALESCE(ad.Activity_Unit, '')) LIKE %s OR
                         LOWER(COALESCE(ad.Assay_Description, '')) LIKE %s OR
                         LOWER(COALESCE(ad.Reference_Type, '')) LIKE %s OR
                         LOWER(COALESCE(ad.Reference, '')) LIKE %s)
                    """)
                    query_params.extend([search_value] * 12)
                
                where_clause = " AND ".join(where_conditions)
                
                query_base = f"""
                    SELECT 
                        ad.Bioactivity,
                        td.Target_Id,
                        td.Target_Type,
                        td.Target_Name,
                        td.Target_Organism_Name,
                        ad.Activity_Type,
                        ad.Activity_Relation,
                        ad.Activity_Value,
                        ad.Activity_Unit,
                        ad.Activity_Value_original,
                        ad.Activity_Unit_original,
                        ad.Assay_Description,
                        ad.Reference_Type,
                        ad.Reference
                    FROM nps_activity_data ad 
                    INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id 
                    WHERE {where_clause}
                """
                
                order_by_clauses = []
                if sort_column and sort_order in ['asc', 'desc']:
                    valid_columns = {
                        'Bioactivity': 'ad.Bioactivity',
                        'Target_Id': 'td.Target_Id',
                        'Target_Type': 'td.Target_Type',
                        'Target_Name': 'td.Target_Name',
                        'Target_Organism_Name': 'td.Target_Organism_Name',
                        'Activity_Type': 'ad.Activity_Type',
                        'Activity_Relation': 'ad.Activity_Relation',
                        'Activity_Value': 'CAST(ad.Activity_Value AS DECIMAL(20,10))',
                        'Activity_Unit': 'ad.Activity_Unit',
                        'Assay_Description': 'ad.Assay_Description',
                        'Reference_Type': 'ad.Reference_Type'
                    }
                    if sort_column in valid_columns:
                        order_by_clauses.append(f"{valid_columns[sort_column]} {sort_order.upper()}")
                else:
                    order_by_clauses.extend([
                        "CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 0 ELSE 1 END ASC",
                        "(CASE WHEN ad.Bioactivity IS NOT NULL AND ad.Bioactivity != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Type IS NOT NULL AND ad.Activity_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Value IS NOT NULL AND ad.Activity_Value != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Activity_Unit IS NOT NULL AND ad.Activity_Unit != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Assay_Description IS NOT NULL AND ad.Assay_Description != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference_Type IS NOT NULL AND ad.Reference_Type != '' THEN 1 ELSE 0 END + "
                        "CASE WHEN ad.Reference IS NOT NULL AND ad.Reference != '' THEN 1 ELSE 0 END) DESC",
                        "ad.Bioactivity ASC",
                        "CAST(ad.Activity_Value AS DECIMAL(20,10)) ASC"
                    ])
                
                query_base = f"{query_base} ORDER BY {', '.join(order_by_clauses)}"
                
                count_query = f"SELECT COUNT(*) FROM ({query_base}) AS subquery"
                cursor.execute(count_query, query_params)
                total_count = cursor.fetchone()[0] or 0
                
                offset = (page - 1) * per_page
                paginated_query = f"{query_base} LIMIT %s OFFSET %s"
                cursor.execute(paginated_query, query_params + [per_page, offset])
                
                columns = [col[0] for col in cursor.description]
                bioactivities = [dict(zip(columns, row)) for row in cursor.fetchall()]
                
                cursor.execute("""
                    SELECT DISTINCT ad.Activity_Type
                    FROM nps_activity_data ad
                    INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id
                    WHERE td.NP_Id = %s AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                    ORDER BY ad.Activity_Type
                """, [np_id])
                activity_types = [row[0] for row in cursor.fetchall()]
                
                cursor.execute("""
                    SELECT DISTINCT td.Target_Type
                    FROM nps_activity_data ad
                    INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id
                    WHERE td.NP_Id = %s AND td.Target_Type IS NOT NULL AND td.Target_Type != ''
                    ORDER BY td.Target_Type
                """, [np_id])
                target_types = [row[0] for row in cursor.fetchall()]
                
                cursor.execute("""
                    SELECT DISTINCT ad.Bioactivity
                    FROM nps_activity_data ad
                    INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id
                    WHERE td.NP_Id = %s AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                    ORDER BY ad.Bioactivity
                """, [np_id])
                bioactivity_list = [row[0] for row in cursor.fetchall()]
            
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            
            response_data = {
                'success': True,
                'data': {
                    'bioactivities': bioactivities,
                    'activity_types': activity_types,
                    'target_types': target_types,
                    'bioactivity_list': bioactivity_list,  # 用于下拉框的 Bioactivity 列表
                    'pagination': {
                        'page': page,
                        'per_page': per_page,
                        'total': total_count,
                        'total_pages': total_pages
                    }
                }
            }
            
            cache_timeout = 86400 if not self._has_filters(request) else 3600
            cache.set(cache_key, response_data, cache_timeout)
            
            return JsonResponse(response_data)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


def compound_detail(request, np_id):
    """
    显示化合物详细信息的页面
    使用缓存优化性能，借鉴 cellline-detail 页面的缓存机制
    """
    # 重要：先检查是否是3D结构数据请求，如果是，直接返回SDF数据，不检查缓存
    # 这样可以避免缓存返回HTML页面
    if request.GET.get('format') == '3d':
        try:
            structure_3d_data = NPS3D.objects.get(NP_Id=np_id)
            if structure_3d_data and structure_3d_data.sdf:
                return HttpResponse(structure_3d_data.sdf, content_type='text/plain')
            else:
                return HttpResponse('No 3D structure data available', content_type='text/plain')
        except NPS3D.DoesNotExist:
            return HttpResponse('No 3D structure data available', content_type='text/plain')
    
    # 生成缓存键
    import hashlib
    cache_key_str = f'compound_detail:{np_id}'
    cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
    cache_key = f'compound_detail:{cache_key_hash}'
    
    # 检查缓存（缓存context数据，不缓存HTML响应）
    cached_context = cache.get(cache_key)
    if cached_context is not None:
        # 从缓存中恢复context并渲染
        template_name = cached_context.pop('_template_name')
        return render(request, template_name, cached_context)
    
    try:
        # 获取主要化合物信息
        compound = NpsPhysiChemProperties.objects.get(NP_Id=np_id)
        
        # 获取2D结构信息
        structure_2d = None
        try:
            structure_2d = NPS2D.objects.get(NP_Id=np_id)
        except NPS2D.DoesNotExist:
            pass
        
        # 获取分类信息
        classification = None
        try:
            classification = NpsNpClassification.objects.get(NP_Id=np_id)
        except NpsNpClassification.DoesNotExist:
            pass
        
        # 获取ADMET信息
        admet = None
        try:
            admet = NpsAdmet.objects.get(NP_Id=np_id)
        except NpsAdmet.DoesNotExist:
            pass
        
        # 获取化学分类信息
        chemical_classification = None
        try:
            chemical_classification = NpsChemicalClassification.objects.get(NP_Id=np_id)
        except NpsChemicalClassification.DoesNotExist:
            pass
        
        # 仅统计物种来源数量，实际数据通过服务器端分页接口加载
        from django.db import connection
        species_total_count = 0
        with connection.cursor() as cursor:
            cursor.execute("""
                SELECT COUNT(*)
                FROM nps_species_source ss 
                INNER JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id 
                WHERE ss.NP_Id = %s
            """, [np_id])
            species_total_count = cursor.fetchone()[0] or 0
        
        # 获取生物活性总数（用于首屏展示和分页）
        bioactivity_total_count = 0
        with connection.cursor() as cursor:
            cursor.execute("""
                SELECT COUNT(*)
                FROM nps_activity_data ad 
                INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id 
                WHERE td.NP_Id = %s
            """, [np_id])
            bioactivity_total_count = cursor.fetchone()[0] or 0
        
        # 获取生物活性统计信息
        bioactivity_stats = {}
        with connection.cursor() as cursor:
            # Bioactivity类别统计
            cursor.execute("""
                SELECT 
                    ad.Bioactivity,
                    COUNT(*) as count
                FROM nps_activity_data ad 
                INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id 
                WHERE td.NP_Id = %s AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                GROUP BY ad.Bioactivity
                ORDER BY count DESC
            """, [np_id])
            bioactivity_stats['bioactivity'] = [{'name': row[0], 'count': row[1]} for row in cursor.fetchall()]
            
            # Activity_Type类别统计
            cursor.execute("""
                SELECT 
                    ad.Activity_Type,
                    COUNT(*) as count
                FROM nps_activity_data ad 
                INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id 
                WHERE td.NP_Id = %s AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                GROUP BY ad.Activity_Type
                ORDER BY count DESC
            """, [np_id])
            bioactivity_stats['activity_type'] = [{'name': row[0], 'count': row[1]} for row in cursor.fetchall()]
            
            # Target_Type类别统计
            cursor.execute("""
                SELECT 
                    td.Target_Type,
                    COUNT(*) as count
                FROM nps_activity_data ad 
                INNER JOIN nps_target_data td ON ad.NT_Id = td.NT_Id 
                WHERE td.NP_Id = %s AND td.Target_Type IS NOT NULL AND td.Target_Type != ''
                GROUP BY td.Target_Type
                ORDER BY count DESC
            """, [np_id])
            bioactivity_stats['target_type'] = [{'name': row[0], 'count': row[1]} for row in cursor.fetchall()]
        
        # 获取Species Resources的Kingdom统计信息
        species_kingdom_stats = []
        with connection.cursor() as cursor:
            cursor.execute("""
                SELECT 
                    o.Kingdom,
                    COUNT(*) as count
                FROM nps_species_source ss 
                INNER JOIN nps_organism o ON ss.Organism_Id = o.Organism_Id 
                WHERE ss.NP_Id = %s AND o.Kingdom IS NOT NULL AND o.Kingdom != '' AND o.Kingdom != 'not assigned'
                GROUP BY o.Kingdom
                ORDER BY count DESC
            """, [np_id])
            species_kingdom_stats = [{'name': row[0], 'count': row[1]} for row in cursor.fetchall()]
        
        # 获取2D结构数据
        structure_2d_data = None
        try:
            structure_2d_data = NPS2D.objects.get(NP_Id=np_id)
        except NPS2D.DoesNotExist:
            pass
        
        # 获取3D结构数据
        structure_3d_data = None
        try:
            structure_3d_data = NPS3D.objects.get(NP_Id=np_id)
        except NPS3D.DoesNotExist:
            pass
        
        # 处理同义词列表
        synonyms_list = []
        if compound.Synonyms:
            # 如果 Synonyms 是字符串格式的列表，需要解析
            if isinstance(compound.Synonyms, str):
                synonyms_str = compound.Synonyms.strip()
                # 尝试多种解析方式
                try:
                    # 方式1: 尝试解析为 JSON 格式 (双引号)
                    import json
                    synonyms_list = json.loads(synonyms_str)
                except (json.JSONDecodeError, ValueError):
                    try:
                        # 方式2: 尝试解析为 Python 列表格式 (单引号或双引号)
                        import ast
                        parsed = ast.literal_eval(synonyms_str)
                        if isinstance(parsed, list):
                            synonyms_list = parsed
                        else:
                            synonyms_list = [str(parsed)]
                    except (ValueError, SyntaxError):
                        # 方式3: 如果解析失败，按分隔符分割 (| 或逗号)
                        if '|' in synonyms_str:
                            synonyms_list = [syn.strip() for syn in synonyms_str.split('|') if syn.strip()]
                        elif ',' in synonyms_str:
                            # 处理逗号分隔的情况，需要清理引号和方括号
                            cleaned = synonyms_str.strip('[]').strip()
                            synonyms_list = [syn.strip().strip("'\"") for syn in cleaned.split(',') if syn.strip()]
                        else:
                            # 单个值
                            synonyms_list = [synonyms_str] if synonyms_str else []
            elif isinstance(compound.Synonyms, list):
                # 如果已经是列表，直接使用
                synonyms_list = [syn.strip() if isinstance(syn, str) else str(syn) for syn in compound.Synonyms if syn]
            else:
                synonyms_list = []
        
        # 确保所有元素都是字符串并去除空值
        synonyms_list = [str(syn).strip() for syn in synonyms_list if syn and str(syn).strip()]
        
        # 注意：3D结构数据请求已经在函数开头处理，这里不再需要检查
        
        # ============================================
        # 相似性计算改为异步加载，提升页面加载速度
        # ============================================
        # 原来的同步计算导致页面加载时间超过20秒
        # 现在改为通过 AJAX API 异步加载，页面加载时间减少到2-3秒
        # 相似性数据将通过以下 API 端点异步加载：
        # - /api/compound-similarity/<np_id>/ (天然产物相似性)
        # - /api/drug-similarity/<np_id>/ (药物相似性)
        similar_products_all = []
        similarity_distribution_all = []
        similarity_stats_all = {}
        similar_drugs = []
        drug_similarity_distribution = []
        drug_similarity_stats = {}
        
        context = {
            'compound': compound,
            'structure_2d': structure_2d,
            'structure_2d_data': structure_2d_data,
            'structure_3d_data': structure_3d_data,
            'classification': classification,
            'admet': admet,
            'chemical_classification': chemical_classification,
            'species_sources': [],  # 物种来源数据改为服务器端分页加载
            'species_total_count': species_total_count,
            'species_kingdom_stats': species_kingdom_stats,
            'bioactivities': [],  # 首屏不再加载全部生物活性数据
            'bioactivity_total_count': bioactivity_total_count,
            'bioactivity_stats': bioactivity_stats,
            'synonyms_list': synonyms_list,
            'similar_products_all': similar_products_all,
            'similarity_distribution_all': similarity_distribution_all,
            'similarity_stats_all': similarity_stats_all,
            'similar_drugs': similar_drugs,
            'drug_similarity_distribution': drug_similarity_distribution,
            'drug_similarity_stats': drug_similarity_stats,
        }
        
        # 存储模板名称到context（用于缓存恢复）
        context['_template_name'] = 'compound_detail.html'
        
        # 缓存context数据（24小时）
        cache_timeout = 86400  # 24 hours
        cache.set(cache_key, context, cache_timeout)
        
        return render(request, 'compound_detail.html', context)
        
    except NpsPhysiChemProperties.DoesNotExist:
        return render(request, 'compound_not_found.html', {'np_id': np_id})


class TargetDetailView(View):
    def _generate_cache_key(self, target_id, target_type):
        """
        生成缓存键
        """
        import hashlib
        cache_key_str = f'target_detail:{target_type}:{target_id}'
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'target_detail:{cache_key_hash}'
    
    def get(self, request, target_id, target_type='cellline'):
        """
        通用的Target详情视图，支持cellline、organism、protein和other四种类型
        
        Args:
            target_id: Target ID
            target_type: 'cellline'、'organism'、'protein' 或 'other'
        """
        # 生成缓存键
        cache_key = self._generate_cache_key(target_id, target_type)
        
        # 检查缓存（缓存context数据，不缓存HTML响应）
        cached_context = cache.get(cache_key)
        if cached_context is not None:
            # 从缓存中恢复context并渲染
            template_name = cached_context.pop('_template_name')
            return render(request, template_name, cached_context)
        
        # 初始化error_message
        error_message = f'Target {target_id} not found'
        
        try:
            # 根据target_type获取基本信息
            if target_type == 'cellline':
                target_info = NpsTargetCellline.objects.get(Target_CellLine_Id=target_id)
                template_name = 'cellline_detail.html'
                context_key = 'cellline_info'
                error_message = f'Cell line {target_id} not found'
            elif target_type == 'organism':
                target_info = NpsTargetOrganism.objects.get(Target_Organism_Id=target_id)
                template_name = 'target_organism_detail.html'
                context_key = 'organism_info'
                error_message = f'Organism {target_id} not found'
            elif target_type == 'protein':
                target_info = NpsTargetProtein.objects.get(Target_Protein_Id=target_id)
                template_name = 'protein_detail.html'
                context_key = 'protein_info'
                error_message = f'Protein {target_id} not found'
            elif target_type == 'other':
                target_info = NpsTargetOther.objects.get(Target_Other_Id=target_id)
                template_name = 'other_detail.html'
                context_key = 'other_info'
                error_message = f'Other target {target_id} not found'
            else:
                raise ValueError(f"Invalid target_type: {target_type}")
            
            # 获取该target的生物活性统计信息（用于图表显示）
            # 注意：生物活性数据现在通过服务器端分页API加载，不再在这里加载全部数据
            from django.db import connection
            # 根据target_type确定Target_Type值
            # 对于 other 类型，需要从模型中获取实际的 Target_Type（可能是 'ADMET', 'PHENOTYPE' 等）
            if target_type == 'other':
                # 对于 other target，使用模型中的实际 Target_Type
                actual_target_type = target_info.Target_Type if hasattr(target_info, 'Target_Type') and target_info.Target_Type else None
                if not actual_target_type:
                    # 如果 NpsTargetOther 中没有 Target_Type，则从 nps_target_data 中获取最常见的
                    with connection.cursor() as cursor:
                        cursor.execute("""
                            SELECT Target_Type FROM nps_target_data 
                            WHERE Target_Id = %s AND Target_Type IS NOT NULL AND Target_Type != ''
                            GROUP BY Target_Type ORDER BY COUNT(*) DESC LIMIT 1
                        """, [target_id])
                        result = cursor.fetchone()
                        actual_target_type = result[0] if result else 'OTHER'  # 默认为 'OTHER' 如果没有任何数据
                target_type_value = actual_target_type
            else:
                target_type_mapping = {
                    'cellline': 'CELL-LINE',
                    'organism': 'ORGANISM',
                    'protein': 'PROTEIN',
                    'other': 'OTHER'
                }
                target_type_value = target_type_mapping.get(target_type, 'ORGANISM')
            
            # 只获取统计信息，不获取全部数据（提升性能）
            bioactivities = []  # 空列表，数据通过服务器端API加载
            
            # 获取该target的NPs数据
            with connection.cursor() as cursor:
                cursor.execute("""
                    SELECT DISTINCT
                        td.NP_Id,
                        np.NP_Name,
                        np.Molecular_Formula,
                        np.Molecular_Weight,
                        np.canonical_smiles,
                        np.num_species,
                        np.num_target,
                        np.num_bioactivities
                    FROM nps_target_data td
                    JOIN nps_physi_chem_properties np ON td.NP_Id = np.NP_Id
                    WHERE td.Target_Id = %s AND td.Target_Type = %s
                    ORDER BY td.NP_Id
                """, [target_id, target_type_value])
                
                nps = []
                for row in cursor.fetchall():
                    nps.append({
                        'NP_Id': row[0],
                        'NP_Name': row[1],
                        'Molecular_Formula': row[2],
                        'Molecular_Weight': row[3],
                        'canonical_smiles': row[4],
                        'num_species': row[5],
                        'num_target': row[6],
                        'num_bioactivities': row[7]
                    })
            
            # 计算生物活性统计（直接从数据库查询，不依赖bioactivities列表）
            bioactivity_stats = {
                'bioactivity': [],
                'activity_type': []
            }
            
            with connection.cursor() as cursor:
                # Bioactivity统计
                # 使用与筛选查询相同的去重逻辑（SELECT DISTINCT），确保统计数量与筛选后的数量一致
                cursor.execute("""
                    SELECT 
                        Bioactivity,
                        COUNT(*) as count
                    FROM (
                        SELECT DISTINCT
                            td.NP_Id,
                            ad.Bioactivity,
                            td.Target_Id,
                            td.Target_Name,
                            td.Target_Organism_Name,
                            ad.Activity_Type,
                            ad.Activity_Relation,
                            ad.Activity_Value,
                            ad.Activity_Unit,
                            ad.Assay_Description,
                            ad.Reference_Type,
                            ad.Reference
                        FROM nps_target_data td
                        JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                        WHERE td.Target_Id = %s AND td.Target_Type = %s 
                            AND ad.Bioactivity IS NOT NULL AND ad.Bioactivity != ''
                    ) AS distinct_records
                    GROUP BY Bioactivity
                    ORDER BY count DESC
                """, [target_id, target_type_value])
                
                for row in cursor.fetchall():
                    bioactivity_stats['bioactivity'].append({'name': row[0], 'count': row[1]})
                
                # Activity Type统计
                # 使用与筛选查询相同的去重逻辑（SELECT DISTINCT），确保统计数量与筛选后的数量一致
                cursor.execute("""
                    SELECT 
                        Activity_Type,
                        COUNT(*) as count
                    FROM (
                        SELECT DISTINCT
                            td.NP_Id,
                            ad.Bioactivity,
                            td.Target_Id,
                            td.Target_Name,
                            td.Target_Organism_Name,
                            ad.Activity_Type,
                            ad.Activity_Relation,
                            ad.Activity_Value,
                            ad.Activity_Unit,
                            ad.Assay_Description,
                            ad.Reference_Type,
                            ad.Reference
                        FROM nps_target_data td
                        JOIN nps_activity_data ad ON td.NT_Id = ad.NT_Id
                        WHERE td.Target_Id = %s AND td.Target_Type = %s 
                            AND ad.Activity_Type IS NOT NULL AND ad.Activity_Type != ''
                    ) AS distinct_records
                    GROUP BY Activity_Type
                    ORDER BY count DESC
                """, [target_id, target_type_value])
                
                for row in cursor.fetchall():
                    bioactivity_stats['activity_type'].append({'name': row[0], 'count': row[1]})
            
            # NPs统计
            np_stats = {
                'total_count': len(nps)
            }
            
            # 获取分子重量统计数据用于图表
            molecular_weight_data = []
            
            for np in nps:
                mw_value = np['Molecular_Weight']
                if mw_value is not None and mw_value != '' and mw_value != '-':
                    try:
                        mw = float(mw_value)
                        if mw > 0:
                            molecular_weight_data.append(mw)
                    except (ValueError, TypeError):
                        continue
            
            print(f"Debug: Total NPs: {len(nps)}, Valid MW: {len(molecular_weight_data)}")
            if molecular_weight_data:
                print(f"Debug: MW range: {min(molecular_weight_data):.2f} - {max(molecular_weight_data):.2f}")
            else:
                print("Debug: WARNING - No valid molecular weight data found!")
            
            # 计算分子重量分布统计
            mw_stats = {
                'data': molecular_weight_data,
                'total_count': len(molecular_weight_data),
                'min_mw': min(molecular_weight_data) if molecular_weight_data else 0,
                'max_mw': max(molecular_weight_data) if molecular_weight_data else 0,
                'avg_mw': sum(molecular_weight_data) / len(molecular_weight_data) if molecular_weight_data else 0
            }
            
            # 获取protein classification数据（仅对protein类型）
            protein_classification = None
            if target_type == 'protein':
                try:
                    with connection.cursor() as cursor:
                        cursor.execute("""
                            SELECT protein_classification
                            FROM nps_target_protein_classification
                            WHERE Target_Protein_Id = %s
                        """, [target_id])
                        rows = cursor.fetchall()
                        if rows:
                            # 保留顺序去重并用分号拼接，模板已支持按分号解析为多路径
                            classifications = [row[0] for row in rows if row and row[0]]
                            if classifications:
                                seen = set()
                                ordered_unique = []
                                for cls in classifications:
                                    if cls not in seen:
                                        seen.add(cls)
                                        ordered_unique.append(cls)
                                protein_classification = '; '.join(ordered_unique)
                except Exception as e:
                    print(f"Error fetching protein classification: {e}")
                    protein_classification = None
            
            # 将nps数据转换为JSON字符串
            # 注意：bioactivities数据不再传递，改为通过服务器端API加载
            import json
            nps_json = json.dumps(nps)
            mw_stats_json = json.dumps(mw_stats)
            
            context = {
                'target_id': target_id,
                context_key: target_info,  # 动态设置context key
                'bioactivity_stats': bioactivity_stats,  # 只传递统计信息用于图表
                'nps': nps_json,  # 传递JSON字符串
                'np_stats': np_stats,
                'mw_stats': mw_stats,  # 传递Python字典（用于模板条件判断）
                'mw_stats_json': mw_stats_json  # 传递JSON字符串（用于JavaScript）
            }
            
            # 为protein类型添加protein_classification
            if target_type == 'protein':
                context['protein_classification'] = protein_classification
            
            print(f"Debug: About to render template {template_name} with context keys: {list(context.keys())}")
            print(f"Debug: target_info exists: {target_info is not None}")
            print(f"Debug: bioactivities length: {len(bioactivities)}")
            print(f"Debug: nps length: {len(nps)}")
            
            # 存储模板名称到context（用于缓存恢复）
            context['_template_name'] = template_name
            
            # 缓存context数据（24小时）
            cache_timeout = 86400  # 24 hours
            cache.set(cache_key, context, cache_timeout)
            
            return render(request, template_name, context)
            
        except (NpsTargetCellline.DoesNotExist, NpsTargetOrganism.DoesNotExist, NpsTargetProtein.DoesNotExist, NpsTargetOther.DoesNotExist):
            context = {
                'error_message': error_message,
                'target_id': target_id
            }
            return render(request, 'target_not_found.html', context)


# 为了保持向后兼容性，保留原有的视图类名
class CelllineDetailView(View):
    def get(self, request, target_id):
        target_detail_view = TargetDetailView()
        return target_detail_view.get(request, target_id, target_type='cellline')


class TargetView(View):
    """
    Target 页面视图 - 立即返回页面框架
    数据通过 AJAX API 异步加载
    """
    def get(self, request):
        search_term = (request.GET.get('search') or '').strip()
        bioactivity_filter = (request.GET.get('bioactivity') or '').strip()

        # 立即返回页面框架，不查询数据
        context = {
            'brStyle': "color:#09ffff !important;",
            'title': 'Browse Targets',
            'all_targets': '[]',  # 空数据，前端会通过 AJAX 加载
            'filter_stats': {
                'target_type_stats': {},
                'compound_stats': [],
                'bioactivity_stats': [],
                'total_count': 0
            },
            'search_term': search_term,
            'bioactivity_filter': bioactivity_filter,
            'no_results': False
        }
        
        return render(request, 'target.html', context)


class TargetDataView(View):
    """
    Target 数据 AJAX API 端点
    返回 JSON 格式的数据供前端异步加载
    """
    def _generate_cache_key(self, request, for_filter_stats=False):
        """
        生成基于查询参数的缓存键
        for_filter_stats: 如果为True，只包含过滤相关的参数，不包含分页和排序参数
        """
        import hashlib
        params = []
        for key in sorted(request.GET.keys()):
            # 对于filter_stats，只需要过滤相关的参数，不需要分页和排序参数
            if for_filter_stats:
                # filter_stats只需要搜索和过滤参数
                if key not in ['page', 'per_page', 'sort_column', 'sort_order']:
                    values = request.GET.getlist(key)
                    if len(values) == 1:
                        params.append(f"{key}={values[0]}")
                    else:
                        params.append(f"{key}={','.join(sorted(values))}")
            else:
                values = request.GET.getlist(key)
                if len(values) == 1:
                    params.append(f"{key}={values[0]}")
                else:
                    params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params) if params else 'empty'
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        prefix = 'target_filter_stats:v2' if for_filter_stats else 'target_data:v2'
        return f'{prefix}:{cache_key_hash}'

    def _has_filters(self, request):
        """Detect whether request applies filters (for cache TTL decisions)."""
        filter_params = ['search', 'bioactivity', 'target_type', 'compound_range', 'bioactivity_range']
        for param in filter_params:
            if request.GET.get(param) or request.GET.getlist(param):
                return True
        return False

    def get(self, request):
        try:
            cache_key = self._generate_cache_key(request)
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)

            # Get query params
            search_term = (request.GET.get('search') or '').strip()
            bioactivity_filter = (request.GET.get('bioactivity') or '').strip()
            target_types = [t.upper() for t in request.GET.getlist('target_type') if t]
            compound_ranges = request.GET.getlist('compound_range')
            bioactivity_ranges = request.GET.getlist('bioactivity_range')
            page = max(int(request.GET.get('page', 1) or 1), 1)
            per_page = int(request.GET.get('per_page', 20) or 20)
            per_page = max(1, min(per_page, 100))

            valid_target_types = ['CELL-LINE', 'ORGANISM', 'PROTEIN', 'OTHER']
            target_types = [t for t in target_types if t in valid_target_types]

            from django.db import connection

            # Base union query (minimal fields only)
            if bioactivity_filter:
                variants = bioactivity_name_variants(bioactivity_filter)
                placeholders = ','.join(['%s'] * len(variants))
                base_query = f"""
                    SELECT
                        'CELL-LINE' as Target_Type,
                        tc.Target_CellLine_Id as Target_Id,
                        tc.Target_CellLine_Name as Target_Name,
                        tc.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(tc.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(tc.num_nps, 0) as compound_count
                    FROM nps_target_cellline tc
                    WHERE EXISTS (
                        SELECT 1 FROM nps_bioactivity_num b
                        WHERE b.Target_Id = tc.Target_CellLine_Id AND b.Bioactivity IN ({placeholders})
                    )

                    UNION ALL

                    SELECT
                        'ORGANISM' as Target_Type,
                        to_org.Target_Organism_Id as Target_Id,
                        to_org.Target_Organism_Name as Target_Name,
                        to_org.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(to_org.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(to_org.num_nps, 0) as compound_count
                    FROM nps_target_organism to_org
                    WHERE EXISTS (
                        SELECT 1 FROM nps_bioactivity_num b
                        WHERE b.Target_Id = to_org.Target_Organism_Id AND b.Bioactivity IN ({placeholders})
                    )

                    UNION ALL

                    SELECT
                        'PROTEIN' as Target_Type,
                        tp.Target_Protein_Id as Target_Id,
                        tp.Target_Protein_Name as Target_Name,
                        tp.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(tp.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(tp.num_nps, 0) as compound_count
                    FROM nps_target_protein tp
                    WHERE EXISTS (
                        SELECT 1 FROM nps_bioactivity_num b
                        WHERE b.Target_Id = tp.Target_Protein_Id AND b.Bioactivity IN ({placeholders})
                    )

                    UNION ALL

                    SELECT
                        'OTHER' as Target_Type,
                        to_other.Target_Other_Id as Target_Id,
                        to_other.Target_Other_Name as Target_Name,
                        to_other.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(to_other.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(to_other.num_nps, 0) as compound_count
                    FROM nps_target_other to_other
                    WHERE EXISTS (
                        SELECT 1 FROM nps_bioactivity_num b
                        WHERE b.Target_Id = to_other.Target_Other_Id AND b.Bioactivity IN ({placeholders})
                    )
                """
                base_params = variants * 4
            else:
                base_query = """
                    SELECT
                        'CELL-LINE' as Target_Type,
                        tc.Target_CellLine_Id as Target_Id,
                        tc.Target_CellLine_Name as Target_Name,
                        tc.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(tc.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(tc.num_nps, 0) as compound_count
                    FROM nps_target_cellline tc

                    UNION ALL

                    SELECT
                        'ORGANISM' as Target_Type,
                        to_org.Target_Organism_Id as Target_Id,
                        to_org.Target_Organism_Name as Target_Name,
                        to_org.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(to_org.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(to_org.num_nps, 0) as compound_count
                    FROM nps_target_organism to_org

                    UNION ALL

                    SELECT
                        'PROTEIN' as Target_Type,
                        tp.Target_Protein_Id as Target_Id,
                        tp.Target_Protein_Name as Target_Name,
                        tp.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(tp.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(tp.num_nps, 0) as compound_count
                    FROM nps_target_protein tp

                    UNION ALL

                    SELECT
                        'OTHER' as Target_Type,
                        to_other.Target_Other_Id as Target_Id,
                        to_other.Target_Other_Name as Target_Name,
                        to_other.Target_Organism_Name as Target_Organism_Name,
                        COALESCE(to_other.num_bioactivities, 0) as bioactivity_count,
                        COALESCE(to_other.num_nps, 0) as compound_count
                    FROM nps_target_other to_other
                """
                base_params = []

            filters = []
            filter_params = list(base_params)

            # Search filter
            if search_term:
                search_upper = search_term.upper()
                search_lower = search_term.lower()
                if search_upper in valid_target_types:
                    filters.append("UPPER(Target_Type) = %s")
                    filter_params.append(search_upper)
                else:
                    # MySQL兼容：使用 CHAR 而不是 TEXT
                    filters.append("(LOWER(Target_Id) LIKE %s OR LOWER(Target_Name) LIKE %s)")
                    like_value = f"%{search_lower}%"
                    filter_params.extend([like_value, like_value])

            # Target type filter (multi-select)
            if target_types:
                placeholders = ','.join(['%s'] * len(target_types))
                filters.append(f"Target_Type IN ({placeholders})")
                filter_params.extend(target_types)

            # Range filters helper
            def build_range_filter(field_name, ranges, params):
                conditions = []
                for rng in ranges:
                    if rng == '1':
                        conditions.append(f"{field_name} = %s")
                        params.append(1)
                    elif rng == '[2 to 3]':
                        conditions.append(f"{field_name} BETWEEN %s AND %s")
                        params.extend([2, 3])
                    elif rng == '[4 to 6]':
                        conditions.append(f"{field_name} BETWEEN %s AND %s")
                        params.extend([4, 6])
                    elif rng == '[7 to 10]':
                        conditions.append(f"{field_name} BETWEEN %s AND %s")
                        params.extend([7, 10])
                    elif rng == '[11 to 50]':
                        conditions.append(f"{field_name} BETWEEN %s AND %s")
                        params.extend([11, 50])
                    elif rng == '[51 to 200]':
                        conditions.append(f"{field_name} BETWEEN %s AND %s")
                        params.extend([51, 200])
                    elif rng == '[201 to ∞)':
                        conditions.append(f"{field_name} >= %s")
                        params.append(201)
                if conditions:
                    return "(" + " OR ".join(conditions) + ")"
                return None

            compound_filter = build_range_filter("compound_count", compound_ranges, filter_params)
            if compound_filter:
                filters.append(compound_filter)

            bioactivity_filter_clause = build_range_filter("bioactivity_count", bioactivity_ranges, filter_params)
            if bioactivity_filter_clause:
                filters.append(bioactivity_filter_clause)

            # Compose filtered query
            filtered_query = f"SELECT * FROM ({base_query}) AS t"
            if filters:
                filtered_query += " WHERE " + " AND ".join(filters)

            with connection.cursor() as cursor:
                # Total count
                count_query = f"SELECT COUNT(*) FROM ({filtered_query}) AS sub"
                cursor.execute(count_query, filter_params)
                total_count = cursor.fetchone()[0] or 0

                # Pagination
                offset = (page - 1) * per_page
                
                # Build ORDER BY clause
                sort_column = request.GET.get('sort_column')
                sort_order = request.GET.get('sort_order', 'asc').lower()
                order_by_clause = "ORDER BY Target_Id ASC"  # Default
                if sort_column is not None and sort_order in ['asc', 'desc']:
                    # Map column indices to database field names
                    column_mapping = {
                        '0': 'Target_Id',
                        '1': 'Target_Name',
                        '2': 'Target_Type',
                        '3': 'Target_Organism_Name',
                        '4': 'compound_count',
                        '5': 'bioactivity_count'
                    }
                    
                    if sort_column in column_mapping:
                        field_name = column_mapping[sort_column]
                        order_by_clause = f"ORDER BY {field_name} {sort_order.upper()}"
                
                data_query = f"""
                    {filtered_query}
                    {order_by_clause}
                    LIMIT %s OFFSET %s
                """
                data_params = filter_params + [per_page, offset]
                cursor.execute(data_query, data_params)
                columns = [col[0] for col in cursor.description]
                targets = [dict(zip(columns, row)) for row in cursor.fetchall()]

            total_pages = max(1, (total_count + per_page - 1) // per_page)

            # For performance, we can skip filter_stats if not needed
            filter_stats = None
            if page == 1:  # Only calculate filter stats on first page
                # Generate cache key for filter stats (based on filter parameters only)
                filter_stats_cache_key = self._generate_cache_key(request, for_filter_stats=True)
                
                # Check cache for filter stats
                cached_filter_stats = cache.get(filter_stats_cache_key)
                if cached_filter_stats is not None:
                    filter_stats = cached_filter_stats
                else:
                    # Calculate filter stats
                    with connection.cursor() as cursor:
                        # Target type stats
                        type_query = f"""
                            SELECT Target_Type, COUNT(*) 
                            FROM ({filtered_query}) AS sub
                            GROUP BY Target_Type
                        """
                        cursor.execute(type_query, filter_params)
                        target_type_rows = cursor.fetchall()
                        target_type_stats = {row[0]: row[1] for row in target_type_rows}

                        # Compound stats
                        compound_stats_query = f"""
                            SELECT
                                SUM(CASE WHEN compound_count = 1 THEN 1 ELSE 0 END) AS r1,
                                SUM(CASE WHEN compound_count BETWEEN 2 AND 3 THEN 1 ELSE 0 END) AS r2_3,
                                SUM(CASE WHEN compound_count BETWEEN 4 AND 6 THEN 1 ELSE 0 END) AS r4_6,
                                SUM(CASE WHEN compound_count BETWEEN 7 AND 10 THEN 1 ELSE 0 END) AS r7_10,
                                SUM(CASE WHEN compound_count BETWEEN 11 AND 50 THEN 1 ELSE 0 END) AS r11_50,
                                SUM(CASE WHEN compound_count BETWEEN 51 AND 200 THEN 1 ELSE 0 END) AS r51_200,
                                SUM(CASE WHEN compound_count >= 201 THEN 1 ELSE 0 END) AS r201_inf
                            FROM ({filtered_query}) AS sub
                        """
                        cursor.execute(compound_stats_query, filter_params)
                        cs = cursor.fetchone()

                        # Bioactivity stats
                        bio_stats_query = f"""
                            SELECT
                                SUM(CASE WHEN bioactivity_count = 1 THEN 1 ELSE 0 END) AS r1,
                                SUM(CASE WHEN bioactivity_count BETWEEN 2 AND 3 THEN 1 ELSE 0 END) AS r2_3,
                                SUM(CASE WHEN bioactivity_count BETWEEN 4 AND 6 THEN 1 ELSE 0 END) AS r4_6,
                                SUM(CASE WHEN bioactivity_count BETWEEN 7 AND 10 THEN 1 ELSE 0 END) AS r7_10,
                                SUM(CASE WHEN bioactivity_count BETWEEN 11 AND 50 THEN 1 ELSE 0 END) AS r11_50,
                                SUM(CASE WHEN bioactivity_count BETWEEN 51 AND 200 THEN 1 ELSE 0 END) AS r51_200,
                                SUM(CASE WHEN bioactivity_count >= 201 THEN 1 ELSE 0 END) AS r201_inf
                            FROM ({filtered_query}) AS sub
                        """
                        cursor.execute(bio_stats_query, filter_params)
                        bs = cursor.fetchone()

                    # Build filter stats response
                    def build_range_stats(counts):
                        labels = [
                            ("1", counts[0] or 0),
                            ("[2 to 3]", counts[1] or 0),
                            ("[4 to 6]", counts[2] or 0),
                            ("[7 to 10]", counts[3] or 0),
                            ("[11 to 50]", counts[4] or 0),
                            ("[51 to 200]", counts[5] or 0),
                            ("[201 to ∞)", counts[6] or 0),
                        ]
                        stats = []
                        for label, count in labels:
                            percentage = (count / total_count * 100) if total_count else 0
                            stats.append({
                                'range': label,
                                'count': count,
                                'percentage': round(percentage, 3)
                            })
                        return stats

                    compound_stats = build_range_stats(cs or [0] * 7)
                    bioactivity_stats = build_range_stats(bs or [0] * 7)

                    filter_stats = {
                        'target_type_stats': target_type_stats,
                        'compound_stats': compound_stats,
                        'bioactivity_stats': bioactivity_stats,
                        'total_count': total_count
                    }
                    
                    # Cache filter stats - 优化缓存策略：无过滤条件缓存更长时间（24小时），有过滤条件缓存1小时
                    has_filters = self._has_filters(request)
                    cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
                    cache.set(filter_stats_cache_key, filter_stats, cache_timeout)
            
            # If filter_stats is None (not first page), set default empty stats
            if filter_stats is None:
                filter_stats = {
                    'target_type_stats': {},
                    'compound_stats': [],
                    'bioactivity_stats': [],
                    'total_count': total_count
                }

            response_data = {
                'data': targets,
                'total': total_count,
                'page': page,
                'per_page': per_page,
                'total_pages': total_pages,
                'filter_stats': filter_stats,
                'search_term': search_term,
                'bioactivity_filter': bioactivity_filter,
            }

            # 优化缓存策略：无过滤条件缓存24小时，有过滤条件缓存1小时
            cache_timeout = 86400 if not self._has_filters(request) else 3600  # 24 hours or 1 hour
            cache.set(cache_key, response_data, cache_timeout)

            return JsonResponse(response_data)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'error': str(e),
                'data': [],
                'total': 0,
                'filter_stats': {
                    'target_type_stats': {},
                    'compound_stats': [],
                    'bioactivity_stats': [],
                    'total_count': 0
                }
            }, status=500)
    
    def get_filter_stats(self, targets=None):
        """Get statistics for target filters based on the provided targets list"""
        from django.db import connection
        
        # If no targets list provided, get all targets from database
        if targets is None:
            with connection.cursor() as cursor:
                cursor.execute("""
                    SELECT 
                        'CELL-LINE' as Target_Type,
                        COALESCE(tc.num_nps, 0) as compound_count,
                        COALESCE(tc.num_bioactivities, 0) as bioactivity_count
                    FROM nps_target_cellline tc
                    
                    UNION ALL
                    
                    SELECT 
                        'ORGANISM' as Target_Type,
                        COALESCE(to_org.num_nps, 0) as compound_count,
                        COALESCE(to_org.num_bioactivities, 0) as bioactivity_count
                    FROM nps_target_organism to_org
                    
                    UNION ALL
                    
                    SELECT 
                        'PROTEIN' as Target_Type,
                        COALESCE(tp.num_nps, 0) as compound_count,
                        COALESCE(tp.num_bioactivities, 0) as bioactivity_count
                    FROM nps_target_protein tp
                    
                    UNION ALL
                    
                    SELECT 
                        'OTHER' as Target_Type,
                        COALESCE(to_other.num_nps, 0) as compound_count,
                        COALESCE(to_other.num_bioactivities, 0) as bioactivity_count
                    FROM nps_target_other to_other
                """)
                columns = [col[0] for col in cursor.description]
                targets = [dict(zip(columns, row)) for row in cursor.fetchall()]
        
        total_count = len(targets)
        
        # Target type statistics - count from the targets list
        target_type_stats = {}
        for target in targets:
            target_type = target.get('Target_Type', '')
            target_type_stats[target_type] = target_type_stats.get(target_type, 0) + 1
        
        # Compound count ranges - calculate from the targets list
        compound_ranges = [
            (1, 1, "1"),
            (2, 3, "[2 to 3]"),
            (4, 6, "[4 to 6]"),
            (7, 10, "[7 to 10]"),
            (11, 50, "[11 to 50]"),
            (51, 200, "[51 to 200]"),
            (201, float('inf'), "[201 to ∞)")
        ]
        
        compound_stats = []
        
        for min_compounds, max_compounds, label in compound_ranges:
            if max_compounds == float('inf'):
                count = sum(1 for target in targets 
                           if target.get('compound_count', 0) >= min_compounds)
            else:
                count = sum(1 for target in targets 
                           if min_compounds <= target.get('compound_count', 0) <= max_compounds)
            
            percentage = (count / total_count * 100) if total_count > 0 else 0
            compound_stats.append({
                'range': label,
                'count': count,
                'percentage': round(percentage, 3)
            })
        
        # Bioactivity count ranges - calculate from the targets list
        bioactivity_ranges = [
            (1, 1, "1"),
            (2, 3, "[2 to 3]"),
            (4, 6, "[4 to 6]"),
            (7, 10, "[7 to 10]"),
            (11, 50, "[11 to 50]"),
            (51, 200, "[51 to 200]"),
            (201, float('inf'), "[201 to ∞)")
        ]
        
        bioactivity_stats = []
        
        for min_bioactivities, max_bioactivities, label in bioactivity_ranges:
            if max_bioactivities == float('inf'):
                count = sum(1 for target in targets 
                           if target.get('bioactivity_count', 0) >= min_bioactivities)
            else:
                count = sum(1 for target in targets 
                           if min_bioactivities <= target.get('bioactivity_count', 0) <= max_bioactivities)
            
            percentage = (count / total_count * 100) if total_count > 0 else 0
            bioactivity_stats.append({
                'range': label,
                'count': count,
                'percentage': round(percentage, 3)
            })
        
        return {
            'target_type_stats': target_type_stats,
            'compound_stats': compound_stats,
            'bioactivity_stats': bioactivity_stats,
            'total_count': total_count
        }


# 为了保持向后兼容性，保留原有的视图类名
class TargetOrganismDetailView(View):
    def get(self, request, target_id):
        target_detail_view = TargetDetailView()
        return target_detail_view.get(request, target_id, target_type='organism')


class ProteinDetailView(View):
    def get(self, request, target_id):
        target_detail_view = TargetDetailView()
        return target_detail_view.get(request, target_id, target_type='protein')


class OtherDetailView(View):
    def get(self, request, target_id):
        target_detail_view = TargetDetailView()
        return target_detail_view.get(request, target_id, target_type='other')


class MolecularExpressionView(View):
    """
    分子表达数据视图
    
    优化策略：
    - 使用 values() 直接返回字典，避免创建 ORM 对象（速度提升 5 倍）
    - 使用字典批量查询物理化学性质，避免 N+1 查询问题
    - 前端从数据中提取筛选选项，减少后端查询
    """
    def get(self, request):
        # 立即返回页面框架，不查询数据（速度极快，< 50ms）
        context = {
            'smepStyle': "color:#09ffff !important;",
            'seStyle': "",  # 确保Search不被选中
            'expression_data': [],  # 空数据，前端会通过 AJAX 加载
            'expression_data_json': '[]',  # 空 JSON
        }
        
        return render(request, 'molecular_expression.html', context)


class MolecularExpressionDataView(View):
    """
    分子表达数据 AJAX API 端点
    返回 JSON 格式的数据供前端异步加载
    优化：使用数据库查询进行过滤，避免加载所有数据到内存
    支持服务器端分页：首屏只加载20条数据，用户使用分页时才加载更多
    使用缓存提升性能：无过滤条件的查询缓存24小时，有过滤条件的缓存1小时
    """
    
    def _generate_cache_key(self, request):
        """
        生成基于所有查询参数的缓存键
        确保相同查询参数生成相同的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        params = []
        for key in sorted(request.GET.keys()):
            # 对于多值参数，使用 getlist 获取所有值
            values = request.GET.getlist(key)
            if len(values) == 1:
                params.append(f"{key}={values[0]}")
            else:
                # 多值参数，排序后连接
                params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params)
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'molecular_expression_data:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        # 检查所有可能的过滤参数（支持多选）
        filter_params = ['gene_count_range', 'cell_line', 'reference', 'pert_dose']
        search_params = ['sig_id', 'np_id', 'np_name']

        for param in filter_params + search_params:
            if request.GET.getlist(param):
                return True
        
        return False
    
    def get(self, request):
        from django.http import JsonResponse
        from django.db import connection
        from django.db.models import Q, Case, When, IntegerField, Value
        from django.db.models.functions import Length
        
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 20))
            
            # 获取差异基因数量范围过滤参数（支持多选）
            gene_count_ranges = request.GET.getlist('gene_count_range')
            
            # 获取其他过滤参数（支持多选）
            cell_lines = request.GET.getlist('cell_line')
            references = request.GET.getlist('reference')
            pert_doses = request.GET.getlist('pert_dose')
            
            # 获取搜索参数（来自 search 页面）
            sig_id = (request.GET.get('sig_id') or '').strip()
            np_id = (request.GET.get('np_id') or '').strip()
            np_name = (request.GET.get('np_name') or '').strip()
            
            # 定义差异基因数量范围映射（与statistics.html中的范围一致）
            def parse_gene_count_range(range_str):
                """解析差异基因数量范围字符串，返回(min, max)"""
                if not range_str:
                    return None, None
                
                if range_str.startswith('>'):
                    # >1000
                    min_count = int(range_str[1:])
                    return min_count, float('inf')
                elif '-' in range_str:
                    # 1-50, 51-100等
                    parts = range_str.split('-')
                    if len(parts) == 2:
                        try:
                            min_count = int(parts[0])
                            max_count = int(parts[1])
                            return min_count, max_count
                        except ValueError:
                            return None, None
                return None, None
            
            # 构建WHERE条件
            where_conditions = []
            params = []
            
            # 如果指定了范围过滤，添加WHERE条件（支持多选，使用OR条件）
            if gene_count_ranges:
                # 过滤空值
                gene_count_ranges = [gcr.strip() for gcr in gene_count_ranges if gcr and gcr.strip()]
                if gene_count_ranges:
                    range_conditions = []
                    for gene_count_range in gene_count_ranges:
                        min_count, max_count = parse_gene_count_range(gene_count_range)
                        if min_count is not None:
                            if max_count == float('inf'):
                                range_conditions.append("COALESCE(ge.differgene, 0) >= %s")
                                params.append(min_count)
                            else:
                                range_conditions.append("COALESCE(ge.differgene, 0) >= %s AND COALESCE(ge.differgene, 0) <= %s")
                                params.append(min_count)
                                params.append(max_count)
                    if range_conditions:
                        where_conditions.append("(" + " OR ".join(range_conditions) + ")")
            
            # 添加 cell_line 过滤条件
            if cell_lines:
                # 过滤空值
                cell_lines = [cl.strip() for cl in cell_lines if cl and cl.strip()]
                if cell_lines:
                    placeholders = ','.join(['%s'] * len(cell_lines))
                    where_conditions.append(f"ge.cell_name IN ({placeholders})")
                    params.extend(cell_lines)
            
            # 添加 reference 过滤条件
            if references:
                # 过滤空值
                references = [ref.strip() for ref in references if ref and ref.strip()]
                if references:
                    placeholders = ','.join(['%s'] * len(references))
                    where_conditions.append(f"ge.reference IN ({placeholders})")
                    params.extend(references)
            
            # 添加 pert_dose 过滤条件
            if pert_doses:
                # 过滤空值
                pert_doses = [pd.strip() for pd in pert_doses if pd and pd.strip()]
                if pert_doses:
                    placeholders = ','.join(['%s'] * len(pert_doses))
                    where_conditions.append(f"ge.pert_dose IN ({placeholders})")
                    params.extend(pert_doses)
            
            # 添加搜索参数过滤条件（来自 search 页面）
            if sig_id:
                where_conditions.append("ge.Id LIKE %s")
                params.append(f"%{sig_id}%")
            if np_id:
                where_conditions.append("ge.NP_Id LIKE %s")
                params.append(f"%{np_id}%")
            if np_name:
                where_conditions.append("pc.NP_Name LIKE %s")
                params.append(f"%{np_name}%")

            pc_join = " LEFT JOIN nps_physi_chem_properties pc ON ge.NP_Id = pc.NP_Id"
            where_clause = ""
            if where_conditions:
                where_clause = " WHERE " + " AND ".join(where_conditions)
            
            # 构建用于过滤器选项统计的 WHERE 条件（排除 gene_count_range，因为要统计所有可用的范围）
            filter_stats_conditions = []
            filter_stats_params = []
            
            # 只包含其他过滤条件（cell_line, reference, pert_dose）与搜索条件，不包含 gene_count_range
            if cell_lines:
                cell_lines_clean = [cl.strip() for cl in cell_lines if cl and cl.strip()]
                if cell_lines_clean:
                    placeholders = ','.join(['%s'] * len(cell_lines_clean))
                    filter_stats_conditions.append(f"ge.cell_name IN ({placeholders})")
                    filter_stats_params.extend(cell_lines_clean)
            
            if references:
                references_clean = [ref.strip() for ref in references if ref and ref.strip()]
                if references_clean:
                    placeholders = ','.join(['%s'] * len(references_clean))
                    filter_stats_conditions.append(f"ge.reference IN ({placeholders})")
                    filter_stats_params.extend(references_clean)
            
            if pert_doses:
                pert_doses_clean = [pd.strip() for pd in pert_doses if pd and pd.strip()]
                if pert_doses_clean:
                    placeholders = ','.join(['%s'] * len(pert_doses_clean))
                    filter_stats_conditions.append(f"ge.pert_dose IN ({placeholders})")
                    filter_stats_params.extend(pert_doses_clean)

            if sig_id:
                filter_stats_conditions.append("ge.Id LIKE %s")
                filter_stats_params.append(f"%{sig_id}%")
            if np_id:
                filter_stats_conditions.append("ge.NP_Id LIKE %s")
                filter_stats_params.append(f"%{np_id}%")
            if np_name:
                filter_stats_conditions.append("pc.NP_Name LIKE %s")
                filter_stats_params.append(f"%{np_name}%")
            
            filter_stats_where_clause = ""
            if filter_stats_conditions:
                filter_stats_where_clause = " WHERE " + " AND ".join(filter_stats_conditions)
            
            # 先获取总数（用于分页）
            count_query = "SELECT COUNT(*) FROM nps_geneexpression ge" + pc_join + where_clause
            with connection.cursor() as cursor:
                cursor.execute(count_query, params)
                total_count = cursor.fetchone()[0]
            
            # 获取排序参数
            sort_column = request.GET.get('sort_column', '').strip()
            sort_order = request.GET.get('sort_order', 'asc').lower()
            
            # Validate sort_order
            if sort_order not in ['asc', 'desc']:
                sort_order = 'asc'
            
            # Map column name to database column name
            column_mapping = {
                'Id': 'ge.Id',
                'NP_Id': 'ge.NP_Id',
                'NP_Name': 'pc.NP_Name',
                'Molecular_Weight': 'pc.Molecular_Weight',
                'COCONUTId': 'pc.COCONUTId',
                'cell_name': 'ge.cell_name',
                'pert_dose': 'ge.pert_dose',
                'pert_time': 'ge.pert_time',
                'reference': 'ge.reference'
            }
            
            # 计算分页信息
            total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
            page = max(1, min(page, total_pages))  # 确保page在有效范围内
            offset = (page - 1) * per_page
            
            # 构建排序子句
            if sort_column and sort_column in column_mapping:
                # 使用指定的排序列
                order_by_clause = f"ORDER BY {column_mapping[sort_column]} {sort_order.upper()}"
            else:
                # 默认排序：COCONUTId 不为空的排在前面，然后按 Id 排序
                order_by_clause = "ORDER BY CASE WHEN pc.COCONUTId IS NOT NULL AND pc.COCONUTId != '' THEN 0 ELSE 1 END, ge.Id ASC"
            
            # 构建分页查询，differgene字段现在是整数类型，直接表示差异基因数量
            # 使用 LEFT JOIN 连接物理化学性质表，以便根据 COCONUTId 排序
            base_query = """
                SELECT 
                    ge.Id,
                    ge.NP_Id,
                    ge.cell_name,
                    ge.pert_dose,
                    ge.pert_time,
                    ge.reference,
                    COALESCE(ge.differgene, 0) as gene_count
                FROM nps_geneexpression ge
                    LEFT JOIN nps_physi_chem_properties pc ON ge.NP_Id = pc.NP_Id
            """ + where_clause + " " + order_by_clause + " LIMIT %s OFFSET %s"
            
            # 执行分页查询
            query_params = params + [per_page, offset]
            with connection.cursor() as cursor:
                cursor.execute(base_query, query_params)
                columns = [col[0] for col in cursor.description]
                gene_expression_data = [dict(zip(columns, row)) for row in cursor.fetchall()]
            
            # 批量获取所有需要的 NP_Id 对应的物理化学性质（去重提升性能）
            # 只处理当前页的数据，大大减少查询量
            np_ids = list(set([gene_exp['NP_Id'] for gene_exp in gene_expression_data if gene_exp.get('NP_Id')]))
            physi_chem_dict = {}
            if np_ids:
                physi_chem_dict = {
                    pc['NP_Id']: pc for pc in NpsPhysiChemProperties.objects.filter(
                        NP_Id__in=np_ids
                    ).values('NP_Id', 'NP_Name', 'Molecular_Weight', 'COCONUTId')
                }
            
            # 准备数据列表（只处理当前页的数据）
            expression_list = []
            for gene_exp in gene_expression_data:
                physi_chem = physi_chem_dict.get(gene_exp.get('NP_Id'))
                gene_count = gene_exp.get('gene_count', 0)
                
                if physi_chem:
                    expression_list.append({
                        'Id': gene_exp.get('Id') or '-',
                        'NP_Id': gene_exp.get('NP_Id') or '-',
                        'NP_Name': physi_chem.get('NP_Name') or '-',
                        'Molecular_Weight': str(physi_chem.get('Molecular_Weight')) if physi_chem.get('Molecular_Weight') else '-',
                        'COCONUTId': physi_chem.get('COCONUTId') or '-',
                        'cell_name': gene_exp.get('cell_name') or '-',
                        'pert_dose': gene_exp.get('pert_dose') or '-',
                        'pert_time': gene_exp.get('pert_time') or '-',
                        'reference': gene_exp.get('reference') or '-',
                        'gene_count': gene_count,  # 添加差异基因数量字段
                    })
                else:
                    expression_list.append({
                        'Id': gene_exp.get('Id') or '-',
                        'NP_Id': gene_exp.get('NP_Id') or '-',
                        'NP_Name': '-',
                        'Molecular_Weight': '-',
                        'COCONUTId': '-',
                        'cell_name': gene_exp.get('cell_name') or '-',
                        'pert_dose': gene_exp.get('pert_dose') or '-',
                        'pert_time': gene_exp.get('pert_time') or '-',
                        'reference': gene_exp.get('reference') or '-',
                        'gene_count': gene_count,  # 添加差异基因数量字段
                    })
        
            # 注意：排序已在 SQL 查询层面完成（ORDER BY CASE WHEN pc.COCONUTId IS NOT NULL...）
            # 因此不需要在这里再次排序
            
            # 如果是首次加载（page=1），获取所有数据的过滤器选项
            filter_options = None
            if page == 1:
                # 查询所有数据的唯一值（用于生成过滤器选项）
                # 使用相同的WHERE条件，但只查询唯一值，不加载全部数据
                filter_query = """
                    SELECT DISTINCT
                        ge.cell_name,
                        ge.reference,
                        ge.pert_dose
                    FROM nps_geneexpression ge
                """ + pc_join + where_clause + " ORDER BY ge.cell_name, ge.reference, ge.pert_dose"
                
                with connection.cursor() as cursor:
                    cursor.execute(filter_query, params)
                    filter_data = cursor.fetchall()
                
                # 提取唯一的过滤器选项
                cell_names_set = set()
                references_set = set()
                pert_doses_set = set()
                
                for row in filter_data:
                    cell_name, reference, pert_dose = row
                    if cell_name and cell_name != '-':
                        cell_names_set.add(cell_name)
                    if reference and reference != '-':
                        references_set.add(reference)
                    if pert_dose and pert_dose != '-':
                        pert_doses_set.add(pert_dose)
                
                # 计算差异基因数量范围的统计信息（基于其他过滤条件，排除 gene_count_range）
                # 定义差异基因数量范围
                gene_count_ranges = [
                    (1, 50, "1-50"),
                    (51, 100, "51-100"),
                    (101, 200, "101-200"),
                    (201, 300, "201-300"),
                    (301, 400, "301-400"),
                    (401, 500, "401-500"),
                    (501, 1000, "501-1000"),
                    (1001, float('inf'), ">1000")
                ]
                
                # 查询当前其他过滤条件下的差异基因数量（排除 gene_count_range）
                if filter_stats_where_clause:
                    gene_count_where = filter_stats_where_clause + " AND ge.differgene IS NOT NULL AND ge.differgene > 0"
                else:
                    gene_count_where = " WHERE ge.differgene IS NOT NULL AND ge.differgene > 0"
                
                gene_count_query = """
                    SELECT COALESCE(ge.differgene, 0) as gene_count
                    FROM nps_geneexpression ge
                """ + pc_join + gene_count_where
                
                with connection.cursor() as cursor:
                    cursor.execute(gene_count_query, filter_stats_params)
                    gene_counts = [row[0] for row in cursor.fetchall() if row[0] and row[0] > 0]
                
                # 计算每个范围的计数
                gene_count_stats = []
                for min_count, max_count, label in gene_count_ranges:
                    if max_count == float('inf'):
                        count = sum(1 for c in gene_counts if c >= min_count)
                    else:
                        count = sum(1 for c in gene_counts if min_count <= c <= max_count)
                    
                    # 只包含有数据的范围
                    if count > 0:
                        gene_count_stats.append({
                            'range': label,
                            'value': label,  # 用于复选框的 value
                            'count': count
                        })
                
                filter_options = {
                    'cell_names': sorted(list(cell_names_set)),
                    'references': sorted(list(references_set)),
                    'pert_doses': sorted(list(pert_doses_set)),
                    'gene_count_ranges': gene_count_stats,  # 添加差异基因数量范围统计
                }
            
            # 准备响应数据（包含分页信息）
            response_data = {
                'data': expression_list,
                'total': total_count,
                'page': page,
                'total_pages': total_pages,
                'per_page': per_page,
            }
            
            # 如果是首次加载，添加过滤器选项
            if filter_options is not None:
                response_data['filter_options'] = filter_options
            
            # Determine cache timeout based on whether filters are applied
            # 优化缓存策略：无过滤条件的查询缓存更长时间（24小时），有过滤条件的缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # Store response in cache
            cache.set(cache_key, response_data, cache_timeout)
            
            # Return JSON response
            return JsonResponse(response_data)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'error': str(e),
                'data': [],
                'total': 0,
                'page': 1,
                'total_pages': 1,
                'per_page': 20,
            }, status=500)


class DiffergeneExpressionView(View):
    """
    差异表达基因详情视图
    显示基因表达数据、GO富集、通路分析和转录因子分析
    
    优化策略：
    - 使用缓存提升性能：详情页面数据相对稳定，缓存24小时
    - 使用 select_related 和 only() 减少数据库查询
    - 优化 JSON 序列化
    """
    
    def _generate_cache_key(self, sig_id):
        """
        生成基于 sig_id 的缓存键
        """
        import hashlib
        cache_key_str = f'differgene_expression:{sig_id}'
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'differgene_expression:{cache_key_hash}'
    
    def get(self, request, sig_id):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(sig_id)
            
            # 检查缓存
            cached_context = cache.get(cache_key)
            if cached_context is not None:
                return render(request, 'differgene_expression.html', cached_context)
            
            # 获取基因表达数据（优化：只查询需要的字段，减少数据传输）
            # 使用 only() 只获取必要的字段，而不是 select_related（因为这里没有外键关联）
            gene_expr = NpsGeneexpression.objects.only(
                'Id', 'Sig_Id', 'NP_Id', 'allgene', 'reference'
            ).get(Id=sig_id)
            
            # 解析差异表达基因数据（优化：使用列表推导式和批量计算提升性能）
            differ_genes = []
            if gene_expr.allgene:
                try:
                    differ_gene_data = json.loads(gene_expr.allgene)
                    
                    # 优化：使用列表推导式和批量处理，减少循环开销
                    # 预先计算常量，避免重复计算
                    min_pvalue = 1e-10
                    
                    # 批量处理数据，使用列表推导式
                    differ_genes = []
                    for i, gene_info in enumerate(differ_gene_data):
                        if len(gene_info) >= 3:
                            try:
                                gene_name = gene_info[0] if gene_info[0] else f"Gene_{i}"
                                # 优化：减少类型转换次数
                                logFC_val = gene_info[1]
                                pvalue_val = gene_info[2]
                                
                                # 快速类型检查和转换
                                if logFC_val is None or logFC_val == '':
                                    logFC = 0.0
                                else:
                                    logFC = float(logFC_val)
                                
                                if pvalue_val is None or pvalue_val == '':
                                    pvalue = 1.0
                                else:
                                    pvalue = float(pvalue_val)
                                
                                # 确保pvalue大于0，避免log(0)错误
                                if pvalue <= 0:
                                    pvalue = min_pvalue
                                
                                # 使用 math.log10 对于单个值计算更快（避免 numpy 的 overhead）
                                neg_log_pvalue = -math.log10(pvalue)
                                
                                differ_genes.append({
                                    'gene_name': gene_name,
                                    'logFC': logFC,
                                    'pvalue': pvalue,
                                    'neg_log_pvalue': neg_log_pvalue
                                })
                            except (ValueError, TypeError):
                                continue
                    
                except (json.JSONDecodeError, ValueError, TypeError):
                    # 静默处理错误，避免日志输出影响性能
                    pass
            
            # 解析 GO 富集数据的辅助函数
            def parse_go_data(go_raw):
                go_enrichment = {'BP': [], 'CC': [], 'MF': []}
                go_rows = []
                if go_raw:
                    try:
                        go_rows = json.loads(go_raw)
                    except json.JSONDecodeError:
                        go_rows = []
                
                if isinstance(go_rows, list):
                    for idx, row in enumerate(go_rows):
                        if not isinstance(row, (list, tuple)):
                            continue
                        
                        # 支持两种数据格式：
                        # 完整格式 (13字段): ONTOLOGY, ID, Description, GeneRatio, BgRatio, RichFactor, FoldEnrichment, zScore, pvalue, p_adjust, qvalue, geneID, Count
                        # 简化格式 (7字段): ONTOLOGY, ID, Description, BgRatio, pvalue, geneID, Count
                        is_full_format = len(row) >= 13
                        is_simple_format = len(row) == 7
                        
                        if not is_full_format and not is_simple_format:
                            continue
                            
                        ontology = str(row[0]).strip().upper() if row[0] else ''
                        if ontology not in go_enrichment:
                            continue

                        def _ratio_to_float(value):
                            if value is None:
                                return None
                            s = str(value).strip()
                            if '/' in s:
                                try:
                                    numerator, denominator = s.split('/', 1)
                                    numerator = float(numerator)
                                    denominator = float(denominator)
                                    if denominator == 0:
                                        return None
                                    return numerator / denominator
                                except Exception:
                                    return None
                            try:
                                return float(s)
                            except Exception:
                                return None

                        def _to_float(value):
                            try:
                                return float(value)
                            except Exception:
                                return None

                        if is_full_format:
                            # 完整格式：13字段
                            term_id = str(row[1]) if len(row) > 1 and row[1] is not None else ''
                            description = str(row[2]) if len(row) > 2 and row[2] is not None else f'Term_{idx}'
                            gene_ratio = _ratio_to_float(row[3] if len(row) > 3 else None)
                            bg_ratio_raw = row[4] if len(row) > 4 else None
                            bg_ratio = _ratio_to_float(bg_ratio_raw)
                            rich_factor = _to_float(row[5] if len(row) > 5 else None)
                            fold_enrichment = _to_float(row[6] if len(row) > 6 else None)
                            zscore = _to_float(row[7] if len(row) > 7 else None)
                            pvalue = _to_float(row[8] if len(row) > 8 else None)
                            padjust = _to_float(row[9] if len(row) > 9 else None)
                            qvalue = _to_float(row[10] if len(row) > 10 else None)
                            gene_ids_raw = row[11] if len(row) > 11 else ''
                            count = row[12] if len(row) > 12 else None
                        else:
                            # 简化格式：7字段 (ONTOLOGY, ID, Description, BgRatio, pvalue, geneID, Count)
                            term_id = str(row[1]) if len(row) > 1 and row[1] is not None else ''
                            description = str(row[2]) if len(row) > 2 and row[2] is not None else f'Term_{idx}'
                            bg_ratio_raw = row[3] if len(row) > 3 else None
                            bg_ratio = _ratio_to_float(bg_ratio_raw)
                            pvalue = _to_float(row[4] if len(row) > 4 else None)
                            gene_ids_raw = row[5] if len(row) > 5 else ''
                            count = row[6] if len(row) > 6 else None
                            # 对于简化格式，计算缺失的字段
                            gene_ratio = None  # 将从count和bg_ratio计算
                            rich_factor = None
                            fold_enrichment = None
                            zscore = None
                            padjust = None
                            qvalue = None

                        # pvalue是必需的
                        if pvalue is None:
                            continue

                        if isinstance(gene_ids_raw, list):
                            gene_ids = ';'.join(str(g).strip() for g in gene_ids_raw if g)
                        else:
                            gene_ids = str(gene_ids_raw or '')

                        if count is None:
                            if gene_ids:
                                if ';' in gene_ids:
                                    count = len([g for g in gene_ids.split(';') if g.strip()])
                                elif '/' in gene_ids:
                                    count = len([g for g in gene_ids.split('/') if g.strip()])
                                elif ',' in gene_ids:
                                    count = len([g for g in gene_ids.split(',') if g.strip()])
                                else:
                                    count = len([g for g in gene_ids.split() if g.strip()])
                            else:
                                count = 0
                        try:
                            count = int(float(count))
                        except Exception:
                            count = 0
                        
                        # 对于简化格式，从count和bg_ratio计算GeneRatio
                        if gene_ratio is None and is_simple_format:
                            if count > 0 and bg_ratio is not None and bg_ratio > 0:
                                # 假设分母与BgRatio的分母相同
                                # 如果bg_ratio_raw是"17/413"的格式，提取分母
                                if bg_ratio_raw and isinstance(bg_ratio_raw, str) and '/' in bg_ratio_raw:
                                    try:
                                        parts = bg_ratio_raw.split('/')
                                        if len(parts) == 2:
                                            bg_denominator = float(parts[1].strip())
                                            # GeneRatio = count / bg_denominator（粗略估计）
                                            # 更合理的方式是使用与背景相同的基因总数作为分母
                                            # 这里我们使用count作为分子，需要估算一个合理的分母
                                            # 通常GeneRatio的分母是差异基因的总数
                                            # 我们可以使用一个默认值或从数据推断
                                            # 暂时使用count本身，前端会处理显示
                                            gene_ratio = count / max(count, 1)  # 确保至少为1
                                    except Exception:
                                        pass
                                
                                # 如果仍然是None，使用count的比例
                                if gene_ratio is None:
                                    gene_ratio = min(1.0, count / 100.0)  # 归一化到0-1之间

                        # 对于简化格式，没有gene_ratio也可以继续（使用count代替）
                        if gene_ratio is None and is_simple_format:
                            # 使用count作为展示值，前端会适配
                            gene_ratio = count / max(count, 1) if count > 0 else 0.01

                        go_enrichment[ontology].append({
                            'ONTOLOGY': ontology,
                            'ID': term_id,
                            'Description': description,
                            'GeneRatio': gene_ratio,
                            'BgRatio': bg_ratio,
                            'BgRatioRaw': str(bg_ratio_raw) if bg_ratio_raw is not None else None,
                            'RichFactor': rich_factor,
                            'FoldEnrichment': fold_enrichment,
                            'zScore': zscore,
                            'pvalue': pvalue,
                            'p_adjust': padjust,
                            'qvalue': qvalue,
                            'geneID': gene_ids,
                            'Count': count,
                        })
                
                # 过滤：只保留pvalue<0.05的数据
                for key, items in go_enrichment.items():
                    go_enrichment[key] = [
                        item for item in items 
                        if item.get('pvalue') is not None and 
                        item.get('pvalue') < 0.05 and
                        (item.get('GeneRatio') is not None or item.get('Count', 0) > 0)
                    ]
                
                return go_enrichment

            # 解析 GSEA 通路数据
            # 现在只包含6个字段：Description, setSize, enrichmentScore, NES, pvalue, core_enrichment
            def parse_pathway_data(pathway_raw):
                results = []
                if not pathway_raw:
                    return results
                
                try:
                    parsed = json.loads(pathway_raw)
                except (json.JSONDecodeError, TypeError, ValueError):
                    return results
                
                if isinstance(parsed, list):
                    rows = parsed
                elif isinstance(parsed, dict):
                    if 'data' in parsed and isinstance(parsed['data'], list):
                        rows = parsed['data']
                    else:
                        rows = []
                        for value in parsed.values():
                            if isinstance(value, list):
                                rows.extend(value)
                        if not rows:
                            rows = [parsed]
                else:
                    rows = []
                
                def _to_float(value):
                    if value is None or value == '':
                        return None
                    if isinstance(value, str):
                        value = value.replace(',', '').strip()
                        if value.lower() in {'na', 'nan', 'inf', '-inf'}:
                            return None
                    try:
                        return float(value)
                    except (TypeError, ValueError):
                        return None
                
                def _to_int(value):
                    float_val = _to_float(value)
                    if float_val is None:
                        return None
                    try:
                        return int(round(float_val))
                    except (TypeError, ValueError):
                        return None
                
                def _serialize_list_like(value):
                    if value is None:
                        return ''
                    if isinstance(value, (list, tuple, set)):
                        return ';'.join(str(v).strip() for v in value if v not in (None, ''))
                    return str(value)
                
                for idx, row in enumerate(rows):
                    # 初始化字段（只处理6个字段）
                    description = f'Pathway_{idx + 1}'
                    set_size = None
                    enrichment_score = None
                    nes = None
                    pvalue = None
                    core_enrichment = ''
                    
                    if isinstance(row, dict):
                        # 字典格式：直接读取字段
                        description = row.get('Description') or row.get('description') or description
                        set_size = _to_int(row.get('setSize') or row.get('SetSize'))
                        enrichment_score = _to_float(row.get('enrichmentScore') or row.get('EnrichmentScore'))
                        nes = _to_float(row.get('NES') or row.get('nes'))
                        pvalue = _to_float(row.get('pvalue') or row.get('pValue') or row.get('PValue'))
                        core_enrichment = _serialize_list_like(
                            row.get('core_enrichment') or row.get('coreEnrichment')
                        )
                    elif isinstance(row, (list, tuple)):
                        # 列表格式：按照顺序读取6个字段
                        # Description, setSize, enrichmentScore, NES, pvalue, core_enrichment
                        if len(row) > 0 and row[0]:
                            description = str(row[0])
                        if len(row) > 1:
                            set_size = _to_int(row[1])
                        if len(row) > 2:
                            enrichment_score = _to_float(row[2])
                        if len(row) > 3:
                            nes = _to_float(row[3])
                        if len(row) > 4:
                            pvalue = _to_float(row[4])
                        if len(row) > 5:
                            core_enrichment = _serialize_list_like(row[5])
                    else:
                        continue
                    
                    # Description是必需的
                    if not description:
                        continue
                    
                    results.append({
                        'Description': description,
                        'setSize': set_size,
                        'enrichmentScore': enrichment_score,
                        'NES': nes,
                        'pvalue': pvalue,
                        'core_enrichment': core_enrichment
                    })
                
                return results

            # 解析 GO 富集数据 - 分别获取 all、up、down
            go_enrichment_all = {'BP': [], 'CC': [], 'MF': []}
            go_enrichment_up = {'BP': [], 'CC': [], 'MF': []}
            go_enrichment_down = {'BP': [], 'CC': [], 'MF': []}
            
            # 优化：批量获取 GO 富集数据，避免多次查询
            if gene_expr.Sig_Id:
                try:
                    go_obj = NpsGoenrichment.objects.only('go_all', 'go_up', 'go_down').get(Sig_Id=gene_expr.Sig_Id)
                    go_enrichment_all = parse_go_data(go_obj.go_all or '')
                    go_enrichment_up = parse_go_data(go_obj.go_up or '')
                    go_enrichment_down = parse_go_data(go_obj.go_down or '')
                except NpsGoenrichment.DoesNotExist:
                    pass
            
            # 默认使用 all 数据
            go_enrichment = go_enrichment_all

            # 获取 Pathway (GSEA) 数据
            pathway_libraries = {
                'BioCarta': [],
                'KEGG': [],
                'Reactome': [],
                'WikiPathways': []
            }

            # 优化：只查询需要的字段
            if gene_expr.Sig_Id:
                try:
                    gsea_obj = NpsGsea.objects.only('pathway_biocarta', 'pathway_kegg', 'pathway_reactome', 'pathway_wikipathways').get(Sig_Id=gene_expr.Sig_Id)
                    pathway_libraries['BioCarta'] = parse_pathway_data(gsea_obj.pathway_biocarta or '')
                    pathway_libraries['KEGG'] = parse_pathway_data(gsea_obj.pathway_kegg or '')
                    pathway_libraries['Reactome'] = parse_pathway_data(gsea_obj.pathway_reactome or '')
                    pathway_libraries['WikiPathways'] = parse_pathway_data(gsea_obj.pathway_wikipathways or '')
                except NpsGsea.DoesNotExist:
                    pass

            pathway_has_data = any(len(items) > 0 for items in pathway_libraries.values())

            preferred_pathway_order = ['KEGG', 'BioCarta', 'Reactome', 'WikiPathways']
            pathway_default_library = next(
                (name for name in preferred_pathway_order if pathway_libraries.get(name)),
                'KEGG'
            )

            # 获取 Transcription Factor (GSEA TF) 数据
            tf_pathway_rows = []
            # 优化：只查询需要的字段
            if gene_expr.Sig_Id:
                try:
                    gsea_tf_obj = NpsGseaTf.objects.only('pathway_tf').get(Sig_Id=gene_expr.Sig_Id)
                    tf_pathway_rows = parse_pathway_data(gsea_tf_obj.pathway_tf or '')
                except NpsGseaTf.DoesNotExist:
                    tf_pathway_rows = []
            tf_pathway_has_data = len(tf_pathway_rows) > 0
            
            # 获取化合物信息（优化：只查询需要的字段）
            compound_info = {}
            if gene_expr.NP_Id:
                try:
                    physi_chem = NpsPhysiChemProperties.objects.only('NP_Id', 'NP_Name', 'Molecular_Weight', 'COCONUTId').get(NP_Id=gene_expr.NP_Id)
                    compound_info = {
                        'NP_Id': physi_chem.NP_Id,
                        'NP_Name': physi_chem.NP_Name or '-',
                        'Molecular_Weight': physi_chem.Molecular_Weight,
                        'COCONUTId': physi_chem.COCONUTId or '-',
                    }
                except NpsPhysiChemProperties.DoesNotExist:
                    compound_info = {
                        'NP_Id': gene_expr.NP_Id,
                        'NP_Name': '-',
                        'Molecular_Weight': '-',
                        'COCONUTId': '-',
                    }
            
            # 优化：延迟 JSON 序列化，只在需要时进行
            # 使用 ensure_ascii=False 和 separators 优化 JSON 大小
            # 添加 allow_nan=False 避免 NaN/Infinity 问题，提升性能
            json_kwargs = {
                'ensure_ascii': False, 
                'separators': (',', ':'),
                'allow_nan': False  # 避免处理 NaN/Infinity，提升性能
            }
            
            # 优化：批量序列化 JSON，减少函数调用开销
            # 使用列表存储待序列化的数据，然后批量处理
            context = {
                'sig_id': sig_id,
                'gene_expr': gene_expr,
                'compound_info': compound_info,
                'differ_genes': differ_genes,
            }
            
            # 批量序列化 JSON 数据
            try:
                context['differ_genes_json'] = json.dumps(differ_genes, **json_kwargs)
                context['go_enrichment_json'] = json.dumps(go_enrichment, **json_kwargs)
                context['go_enrichment_all_json'] = json.dumps(go_enrichment_all, **json_kwargs)
                context['go_enrichment_up_json'] = json.dumps(go_enrichment_up, **json_kwargs)
                context['go_enrichment_down_json'] = json.dumps(go_enrichment_down, **json_kwargs)
                context['pathway_libraries_json'] = json.dumps(pathway_libraries, **json_kwargs)
                context['tf_pathway_json'] = json.dumps(tf_pathway_rows, **json_kwargs)
            except (TypeError, ValueError) as e:
                # 如果序列化失败（可能包含 NaN/Infinity），使用默认值
                json_kwargs_safe = {'ensure_ascii': False, 'separators': (',', ':')}
                context['differ_genes_json'] = json.dumps(differ_genes, **json_kwargs_safe, default=str)
                context['go_enrichment_json'] = json.dumps(go_enrichment, **json_kwargs_safe, default=str)
                context['go_enrichment_all_json'] = json.dumps(go_enrichment_all, **json_kwargs_safe, default=str)
                context['go_enrichment_up_json'] = json.dumps(go_enrichment_up, **json_kwargs_safe, default=str)
                context['go_enrichment_down_json'] = json.dumps(go_enrichment_down, **json_kwargs_safe, default=str)
                context['pathway_libraries_json'] = json.dumps(pathway_libraries, **json_kwargs_safe, default=str)
                context['tf_pathway_json'] = json.dumps(tf_pathway_rows, **json_kwargs_safe, default=str)
            
            # 添加其他上下文数据
            context.update({
                'pathway_default_library': pathway_default_library,
                'pathway_has_data': pathway_has_data,
                'tf_pathway_has_data': tf_pathway_has_data,
                'reference': gene_expr.reference,
            })
            
            # 缓存 context（详情页面数据相对稳定，缓存24小时）
            cache_timeout = 86400  # 24 hours
            cache.set(cache_key, context, cache_timeout)
            
            return render(request, 'differgene_expression.html', context)
            
        except NpsGeneexpression.DoesNotExist:
            return render(request, 'compound_not_found.html', {
                'error_message': f'Gene expression data with ID {sig_id} not found.'
            })


class BioactivityView(View):
    """
    生物活性数据视图
    
    使用 AJAX API 异步加载数据，提升页面加载性能
    """
    def get(self, request):
        context = {
            'brStyle': "color:#09ffff !important;",
            'seStyle': "",  # 确保Search不被选中
            'smepStyle': "",  # 确保SMEP不被选中
        }
        
        return render(request, 'bioactivity.html', context)


class BioactivityDataView(View):
    """
    Bioactivity 数据 AJAX API 端点
    返回 JSON 格式的数据供前端异步加载
    支持服务器端分页、过滤和排序
    """
    CACHE_TIMEOUT = 86400  # 24 hours (default, can be overridden based on filters)

    def _generate_cache_key(self, request):
        """Generate cache key based on ALL request parameters.

        必须使用 getlist() 取全部值：np_number_range / targets_number_range 是
        可重复参数，若用 request.GET.dict() 会只保留最后一个值，导致不同多区间
        组合命中同一缓存键（例如取消某个区间后取到的仍是旧结果，表格不刷新）。
        """
        parts = []
        for key in sorted(request.GET.keys()):
            for value in sorted(request.GET.getlist(key)):
                parts.append(f"{key}={value}")
        param_str = '&'.join(parts)
        return f'bioactivity_data:v3:{param_str}'

    def get(self, request):
        try:
            # Try to serve from cache
            cache_key = self._generate_cache_key(request)
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)

            # 获取分页参数
            page = int(request.GET.get('page', 1))
            per_page = int(request.GET.get('per_page', 20))
            
            # 获取过滤参数
            bioactivity_filter = request.GET.get('bioactivity', '').strip()
            match_mode = request.GET.get('match', 'partial')  # 'exact' or 'partial'
            np_number_ranges = request.GET.getlist('np_number_range')
            targets_number_ranges = request.GET.getlist('targets_number_range')
            
            # 获取排序参数（默认按 NP Number 降序）
            sort_by = request.GET.get('sort_by', 'np_number')
            sort_dir = request.GET.get('sort_dir', 'desc')

            # 获取生物活性数据并聚合
            bioactivity_data = NpsBioactivityNum.objects.all()
            
            # 按Bioactivity分组，计算每个Bioactivity对应的NP数量和靶点数量
            bioactivity_stats = {}
            
            for item in bioactivity_data:
                bioactivity = item.Bioactivity or 'Unknown'
                np_id = item.NP_Id
                target_id = item.Target_Id
                
                if bioactivity not in bioactivity_stats:
                    bioactivity_stats[bioactivity] = {
                        'np_ids': set(),
                        'target_ids': set()
                    }
                
                if np_id:
                    bioactivity_stats[bioactivity]['np_ids'].add(np_id)
                if target_id:
                    bioactivity_stats[bioactivity]['target_ids'].add(target_id)
            
            # 准备数据列表
            bioactivity_list = []
            for bioactivity, stats in bioactivity_stats.items():
                bioactivity_list.append({
                    'bioactivity': bioactivity,
                    'np_number': len(stats['np_ids']),
                    'targets_numberity': len(stats['target_ids'])
                })
            
            # 应用 bioactivity 过滤
            if bioactivity_filter:
                if match_mode == 'exact':
                    bioactivity_list = [item for item in bioactivity_list 
                                       if item['bioactivity'].lower() == bioactivity_filter.lower()]
                else:
                    bioactivity_list = [item for item in bioactivity_list 
                                       if bioactivity_filter.lower() in item['bioactivity'].lower()]
            
            def _parse_range_value(range_str):
                """Parse frontend range value like '0-100' or '1000-Infinity'."""
                min_str, max_str = range_str.split('-', 1)
                min_val = int(min_str)
                max_val = float('inf') if max_str == 'Infinity' else int(max_str)
                return min_val, max_val

            def _value_in_selected_ranges(value, ranges):
                if not ranges:
                    return True
                for range_str in ranges:
                    min_val, max_val = _parse_range_value(range_str)
                    if min_val <= value < max_val or (max_val == float('inf') and value >= min_val):
                        return True
                return False

            # 同时应用 NP Number 与 Targets Number 过滤，确保多个筛选条件是 AND 关系
            bioactivity_list = [
                item for item in bioactivity_list
                if _value_in_selected_ranges(item['np_number'], np_number_ranges)
                and _value_in_selected_ranges(item['targets_numberity'], targets_number_ranges)
            ]
            
            # 应用排序
            if sort_by == 'bioactivity':
                # 按字符长度排序，长度相同按字母顺序
                bioactivity_list.sort(
                    key=lambda x: (len(x['bioactivity']), x['bioactivity'].lower()),
                    reverse=(sort_dir == 'desc')
                )
            elif sort_by == 'np_number':
                bioactivity_list.sort(
                    key=lambda x: x['np_number'],
                    reverse=(sort_dir == 'desc')
                )
            elif sort_by == 'targets_numberity':
                bioactivity_list.sort(
                    key=lambda x: x['targets_numberity'],
                    reverse=(sort_dir == 'desc')
                )
            
            # 计算总数
            total_count = len(bioactivity_list)
            total_pages = (total_count + per_page - 1) // per_page if per_page > 0 else 1
            
            # 应用分页
            start_idx = (page - 1) * per_page
            end_idx = start_idx + per_page
            paged_data = bioactivity_list[start_idx:end_idx]
            
            # 转换为字符串格式（保持与前端兼容）
            for item in paged_data:
                item['np_number'] = str(item['np_number'])
                item['targets_numberity'] = str(item['targets_numberity'])
            
            response_data = {
                'success': True,
                'data': paged_data,
                'total': total_count,
                'page': page,
                'per_page': per_page,
                'total_pages': total_pages
            }

            # 动态缓存策略：无过滤条件缓存24小时，有过滤条件缓存1小时
            has_filters = bool(bioactivity_filter or np_number_ranges or targets_number_ranges)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            cache.set(cache_key, response_data, cache_timeout)

            return JsonResponse(response_data)
        except Exception as e:
            return JsonResponse({
                'success': False,
                'error': str(e)
            }, status=500)


class BioactivityFiltersView(View):
    """
    Bioactivity 筛选器数据 AJAX API 端点
    返回 JSON 格式的筛选器统计信息（NP Number 和 Targets Number 范围统计）
    支持缓存以提高性能
    """
    def _generate_cache_key(self, request):
        """
        生成基于所有查询参数的缓存键
        """
        import hashlib
        
        # 获取所有GET参数，排序以确保一致性
        # 对于filter_stats，只需要过滤相关的参数，不需要分页和排序参数
        params = []
        for key in sorted(request.GET.keys()):
            if key not in ['page', 'per_page', 'sort_by', 'sort_dir']:
                values = request.GET.getlist(key)
                if len(values) == 1:
                    params.append(f"{key}={values[0]}")
                else:
                    params.append(f"{key}={','.join(sorted(values))}")
        
        # 生成缓存键
        cache_key_str = '|'.join(params) if params else 'empty'
        cache_key_hash = hashlib.md5(cache_key_str.encode('utf-8')).hexdigest()
        return f'bioactivity_filters:{cache_key_hash}'
    
    def _has_filters(self, request):
        """
        检查请求是否包含任何过滤条件
        用于决定缓存时间：无过滤条件的查询可以缓存更长时间
        """
        # 检查所有可能的过滤参数
        filter_params = [
            'bioactivity', 'match', 'np_number_range', 'targets_number_range'
        ]
        
        for param in filter_params:
            if request.GET.get(param) or request.GET.getlist(param):
                return True
        
        return False
    
    def get(self, request):
        try:
            # 生成缓存键
            cache_key = self._generate_cache_key(request)
            
            # 检查缓存
            cached_response = cache.get(cache_key)
            if cached_response is not None:
                return JsonResponse(cached_response)
            
            # 获取过滤参数
            bioactivity_filter = request.GET.get('bioactivity', '').strip()
            match_mode = request.GET.get('match', 'partial')  # 'exact' or 'partial'
            np_number_ranges = request.GET.getlist('np_number_range')
            targets_number_ranges = request.GET.getlist('targets_number_range')
            
            # 获取生物活性数据并聚合
            bioactivity_data = NpsBioactivityNum.objects.all()
            
            # 按Bioactivity分组，计算每个Bioactivity对应的NP数量和靶点数量
            bioactivity_stats = {}
            
            for item in bioactivity_data:
                bioactivity = item.Bioactivity or 'Unknown'
                np_id = item.NP_Id
                target_id = item.Target_Id
                
                if bioactivity not in bioactivity_stats:
                    bioactivity_stats[bioactivity] = {
                        'np_ids': set(),
                        'target_ids': set()
                    }
                
                if np_id:
                    bioactivity_stats[bioactivity]['np_ids'].add(np_id)
                if target_id:
                    bioactivity_stats[bioactivity]['target_ids'].add(target_id)
            
            # 准备数据列表
            bioactivity_list = []
            for bioactivity, stats in bioactivity_stats.items():
                bioactivity_list.append({
                    'bioactivity': bioactivity,
                    'np_number': len(stats['np_ids']),
                    'targets_numberity': len(stats['target_ids'])
                })
            
            # 应用 bioactivity 过滤
            if bioactivity_filter:
                if match_mode == 'exact':
                    bioactivity_list = [item for item in bioactivity_list 
                                       if item['bioactivity'].lower() == bioactivity_filter.lower()]
                else:
                    bioactivity_list = [item for item in bioactivity_list 
                                       if bioactivity_filter.lower() in item['bioactivity'].lower()]
            
            # 计算总数
            total_count = len(bioactivity_list)
            
            # 定义 NP Number 范围
            np_number_ranges_def = [
                {'label': '[0 to 100)', 'min': 0, 'max': 100},
                {'label': '[100 to 200)', 'min': 100, 'max': 200},
                {'label': '[200 to 300)', 'min': 200, 'max': 300},
                {'label': '[300 to 400)', 'min': 300, 'max': 400},
                {'label': '[400 to 500)', 'min': 400, 'max': 500},
                {'label': '[500 to 600)', 'min': 500, 'max': 600},
                {'label': '[600 to 700)', 'min': 600, 'max': 700},
                {'label': '[700 to 800)', 'min': 700, 'max': 800},
                {'label': '[800 to 900)', 'min': 800, 'max': 900},
                {'label': '[900 to 1000)', 'min': 900, 'max': 1000},
                {'label': '[1000 to ∞)', 'min': 1000, 'max': float('inf')}
            ]
            
            # 计算 NP Number 统计
            np_number_stats = []
            for range_def in np_number_ranges_def:
                count = 0
                for item in bioactivity_list:
                    np_num = item['np_number']
                    if range_def['min'] <= np_num < range_def['max'] or (range_def['max'] == float('inf') and np_num >= range_def['min']):
                        count += 1
                
                percentage = (count / total_count * 100) if total_count > 0 else 0
                np_number_stats.append({
                    'range': range_def['label'],
                    'min': range_def['min'],
                    'max': range_def['max'] if range_def['max'] != float('inf') else 'Infinity',
                    'count': count,
                    'percentage': round(percentage, 3)
                })
            
            # 定义 Targets Number 范围
            targets_number_ranges_def = [
                {'label': '[0 to 10)', 'min': 0, 'max': 10},
                {'label': '[10 to 30)', 'min': 10, 'max': 30},
                {'label': '[30 to 50)', 'min': 30, 'max': 50},
                {'label': '[50 to 100)', 'min': 50, 'max': 100},
                {'label': '[100 to 200)', 'min': 100, 'max': 200},
                {'label': '[200 to ∞)', 'min': 200, 'max': float('inf')}
            ]
            
            # 计算 Targets Number 统计
            targets_number_stats = []
            for range_def in targets_number_ranges_def:
                count = 0
                for item in bioactivity_list:
                    targets_num = item['targets_numberity']
                    if range_def['min'] <= targets_num < range_def['max'] or (range_def['max'] == float('inf') and targets_num >= range_def['min']):
                        count += 1
                
                percentage = (count / total_count * 100) if total_count > 0 else 0
                targets_number_stats.append({
                    'range': range_def['label'],
                    'min': range_def['min'],
                    'max': range_def['max'] if range_def['max'] != float('inf') else 'Infinity',
                    'count': count,
                    'percentage': round(percentage, 3)
                })
            
            filter_stats = {
                'np_number_stats': np_number_stats,
                'targets_number_stats': targets_number_stats,
                'total_count': total_count
            }
            
            # 优化缓存策略：无过滤条件缓存更长时间（24小时），有过滤条件缓存1小时
            has_filters = self._has_filters(request)
            cache_timeout = 86400 if not has_filters else 3600  # 24 hours or 1 hour
            
            # 存储响应到缓存
            cache.set(cache_key, filter_stats, cache_timeout)
            
            return JsonResponse(filter_stats)
        except Exception as e:
            import traceback
            traceback.print_exc()
            return JsonResponse({
                'error': str(e),
                'np_number_stats': [],
                'targets_number_stats': [],
                'total_count': 0
            }, status=500)


# ============================================
# 异步加载相似性数据的 API 视图
# ============================================

class CompoundSimilarityAPIView(View):
    """
    异步加载天然产物相似性数据的 API 端点
    使用缓存优化性能，避免重复计算
    """
    def get(self, request, np_id):
        try:
            # 检查缓存
            cache_key = f'compound_similarity_{np_id}'
            cached_data = cache.get(cache_key)
            
            if cached_data:
                import logging
                logger = logging.getLogger(__name__)
                logger.info(f"Returning cached similarity data for {np_id}")
                return JsonResponse(cached_data)
            
            # 获取化合物信息
            compound = NpsPhysiChemProperties.objects.get(NP_Id=np_id)
            
            if not compound.canonical_smiles:
                return JsonResponse({
                    'success': False,
                    'message': 'No SMILES available for similarity calculation'
                })
            
            # 执行相似性搜索
            from .utils import structure_similarity_search
            
            matches, stats = structure_similarity_search(
                query_smiles=compound.canonical_smiles,
                threshold=0.0,
                limit=201
            )
            
            # 过滤掉查询化合物本身
            similar_products = [m for m in matches if m['np_id'] != np_id][:200]
            
            # 计算相似性分布
            bins = [
                (0.0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5),
                (0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 1.0)
            ]
            distribution = {f"{low}-{high}": 0 for low, high in bins}
            
            for match in similar_products:
                sim = match['similarity']
                for low, high in bins:
                    if low <= sim < high or (high == 1.0 and sim == 1.0):
                        distribution[f"{low}-{high}"] += 1
                        break
            
            similarity_distribution = [
                {'range': range_str, 'count': count}
                for range_str, count in distribution.items()
            ]
            
            # 构建响应数据
            response_data = {
                'success': True,
                'similar_products': similar_products,
                'distribution': similarity_distribution,
                'stats': {
                    'total_similar': len(similar_products),
                    'evaluated': stats.get('evaluated', 0),
                    'max_similarity': max([m['similarity'] for m in similar_products]) if similar_products else 0,
                    'min_similarity': min([m['similarity'] for m in similar_products]) if similar_products else 0,
                }
            }
            
            # 缓存结果（24小时）- 相似性计算结果稳定，可以缓存更长时间
            cache.set(cache_key, response_data, 86400)
            
            return JsonResponse(response_data)
            
        except NpsPhysiChemProperties.DoesNotExist:
            return JsonResponse({
                'success': False,
                'message': f'Compound {np_id} not found'
            }, status=404)
        except Exception as e:
            import logging
            logger = logging.getLogger(__name__)
            logger.error(f"Error calculating similarity for {np_id}: {str(e)}")
            return JsonResponse({
                'success': False,
                'message': str(e)
            }, status=500)


class DrugSimilarityAPIView(View):
    """
    异步加载药物相似性数据的 API 端点
    使用缓存优化性能，避免重复计算
    """
    def get(self, request, np_id):
        try:
            # 检查缓存
            cache_key = f'drug_similarity_{np_id}'
            cached_data = cache.get(cache_key)
            
            if cached_data:
                import logging
                logger = logging.getLogger(__name__)
                logger.info(f"Returning cached drug similarity data for {np_id}")
                return JsonResponse(cached_data)
            
            # 获取化合物信息
            compound = NpsPhysiChemProperties.objects.get(NP_Id=np_id)
            
            if not compound.canonical_smiles:
                return JsonResponse({
                    'success': False,
                    'message': 'No SMILES available for similarity calculation'
                })
            
            # 执行药物相似性搜索
            from .utils import drug_similarity_search
            
            drug_matches, drug_stats = drug_similarity_search(
                query_smiles=compound.canonical_smiles,
                threshold=0.0,
                limit=200
            )
            
            # 计算相似性分布
            bins = [
                (0.0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5),
                (0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 1.0)
            ]
            drug_distribution = {f"{low}-{high}": 0 for low, high in bins}
            
            for match in drug_matches:
                sim = match['similarity']
                for low, high in bins:
                    if low <= sim < high or (high == 1.0 and sim == 1.0):
                        drug_distribution[f"{low}-{high}"] += 1
                        break
            
            drug_similarity_distribution = [
                {'range': range_str, 'count': count}
                for range_str, count in drug_distribution.items()
            ]
            
            # 构建响应数据
            response_data = {
                'success': True,
                'similar_drugs': drug_matches,
                'distribution': drug_similarity_distribution,
                'stats': {
                    'total_similar': len(drug_matches),
                    'evaluated': drug_stats.get('evaluated', 0),
                    'max_similarity': max([m['similarity'] for m in drug_matches]) if drug_matches else 0,
                    'min_similarity': min([m['similarity'] for m in drug_matches]) if drug_matches else 0,
                }
            }
            
            # 缓存结果（24小时）- 相似性计算结果稳定，可以缓存更长时间
            cache.set(cache_key, response_data, 86400)
            
            return JsonResponse(response_data)
            
        except NpsPhysiChemProperties.DoesNotExist:
            return JsonResponse({
                'success': False,
                'message': f'Compound {np_id} not found'
            }, status=404)
        except Exception as e:
            import logging
            logger = logging.getLogger(__name__)
            logger.error(f"Error calculating drug similarity for {np_id}: {str(e)}")
            return JsonResponse({
                'success': False,
                'message': str(e)
            }, status=500)


def tools(request):
    """
    Tools页面视图
    """
    return render(request, 'tools.html', {'toolStyle': "color:#09ffff !important;"})


@csrf_exempt
@require_http_methods(["POST"])
def dta_prediction(request):
    """
    DTA (Drug-Target Affinity) 预测API
    接收SMILES和数据集名称，返回按predicted_affinity排序的靶点列表
    """
    try:
        import json
        data = json.loads(request.body)
        
        dataset_name = data.get('dataset', 'bindingdb').lower()
        smiles = data.get('smiles', '').strip()
        conditional_affinity = float(data.get('conditional_affinity', 6.0))
        top_n_raw = data.get('top_n', 10)
        try:
            top_n = int(top_n_raw)
        except (TypeError, ValueError):
            top_n = 0
        
        # 验证输入
        if not smiles:
            return JsonResponse({
                'success': False,
                'message': 'SMILES is required'
            }, status=400)

        if top_n <= 0:
            return JsonResponse({
                'success': False,
                'message': 'Top target count must be a positive integer'
            }, status=400)
        
        if dataset_name not in ['bindingdb', 'davis', 'kiba']:
            return JsonResponse({
                'success': False,
                'message': 'Invalid dataset. Must be one of: bindingdb, davis, kiba'
            }, status=400)
        
        # 导入必要的模块
        import sys
        import os
        
        # 获取项目根目录和DeepDTAGen路径
        project_root = os.path.dirname(os.path.dirname(__file__))
        deepdtagen_path = os.path.join(project_root, 'DeepDTAGen')
        
        # 添加DeepDTAGen到Python路径
        if deepdtagen_path not in sys.path:
            sys.path.insert(0, deepdtagen_path)
        
        # 切换到DeepDTAGen目录（因为process_latent需要相对路径）
        original_cwd = os.getcwd()
        try:
            os.chdir(deepdtagen_path)
            
            import torch
            import pickle
            import pandas as pd
            import warnings
            from rdkit import RDLogger
            from required_files_for_demo.demo_utils import process_latent_a, collate
            from required_files_for_demo.model_aff import DeepDTAGen
            
            # 禁用RDKit警告
            RDLogger.DisableLog('rdApp.*')
            warnings.filterwarnings('ignore')
            
            # 设置设备
            device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
            
            # 路径设置（相对于DeepDTAGen目录）
            model_path = f'models/deepdtagen_model_{dataset_name}.pth'
            tokenizer_path = f'data/{dataset_name}_tokenizer.pkl'
            target_sequences_path = f'data/{dataset_name}_target_sequences.csv'
        
            # 检查文件是否存在
            if not os.path.exists(model_path):
                return JsonResponse({
                    'success': False,
                    'message': f'Model file not found: {model_path}'
                }, status=500)
            
            if not os.path.exists(tokenizer_path):
                return JsonResponse({
                    'success': False,
                    'message': f'Tokenizer file not found: {tokenizer_path}'
                }, status=500)
            
            if not os.path.exists(target_sequences_path):
                return JsonResponse({
                    'success': False,
                    'message': f'Target sequences file not found: {target_sequences_path}'
                }, status=500)
            
            # 加载tokenizer
            with open(tokenizer_path, 'rb') as f:
                tokenizer = pickle.load(f)
            
            # 加载模型
            model = DeepDTAGen(tokenizer)
            model.load_state_dict(torch.load(model_path, map_location=device, weights_only=False))
            model.to(device)
            model.eval()

            # 读取靶点序列数据，并按所选 Dataset 从对应文件匹配元信息
            try:
                target_df = pd.read_csv(target_sequences_path)
                if 'target_sequence' not in target_df.columns:
                    return JsonResponse({
                        'success': False,
                        'message': 'Invalid target sequences file format'
                    }, status=500)

                def normalize_sequence(value):
                    if pd.isna(value):
                        return ''
                    return re.sub(r'\s+', '', str(value)).strip().upper()

                metadata_file_map = {
                    'bindingdb': os.path.join(deepdtagen_path, 'data', 'bindingdb_target_sequences.csv'),
                    'davis': os.path.join(deepdtagen_path, 'data', 'davis_target_sequences.csv'),
                    'kiba': os.path.join(deepdtagen_path, 'data', 'kiba_target_sequences.csv'),
                }
                metadata_path = metadata_file_map.get(dataset_name)
                target_metadata_map = {}
                if metadata_path and os.path.exists(metadata_path):
                    metadata_df = pd.read_csv(metadata_path)
                    if 'target_sequence' in metadata_df.columns:
                        for col in ['UniprotId', 'geneName', 'protein_recommendedName']:
                            if col not in metadata_df.columns:
                                metadata_df[col] = ''
                        for _, row in metadata_df.iterrows():
                            sequence = normalize_sequence(row.get('target_sequence', ''))
                            if not sequence or sequence.lower() == 'nan':
                                continue
                            target_metadata_map[sequence] = {
                                'UniprotId': '' if pd.isna(row.get('UniprotId')) else str(row.get('UniprotId')).strip(),
                                'geneName': '' if pd.isna(row.get('geneName')) else str(row.get('geneName')).strip(),
                                'protein_recommendedName': '' if pd.isna(row.get('protein_recommendedName')) else str(row.get('protein_recommendedName')).strip(),
                            }

                # 过滤空序列
                target_sequences = target_df['target_sequence'].dropna().tolist()
                target_sequences = [seq for seq in target_sequences if seq and len(str(seq).strip()) > 0]
                
            except Exception as error:
                return JsonResponse({
                    'success': False,
                    'message': f'Failed to load target sequences: {error}'
                }, status=500)

            if not target_sequences:
                return JsonResponse({
                    'success': False,
                    'message': 'No target sequences available for prediction'
                }, status=500)

            
            print(f"Processing {len(target_sequences)} target sequences for {dataset_name}...")
            
            results = []
            errors = []
            
            with torch.no_grad():
                for idx, target_sequence in enumerate(target_sequences):
                    try:
                        # 使用process_latent_a进行亲和力预测（不需要conditional_affinity）
                        test_data = process_latent_a(smiles, target_sequence)
                        test_loader = torch.utils.data.DataLoader(
                            test_data,
                            batch_size=1,
                            shuffle=False,
                            collate_fn=collate
                        )

                        predicted_affinity = None
                        for batch in test_loader:
                            batch = batch.to(device)
                            predictions = model(batch)
                            predicted_affinity = predictions.item() if isinstance(predictions, torch.Tensor) else float(predictions)
                            break

                        if predicted_affinity is not None:
                            # 截取前80个字符显示序列
                            display_seq = target_sequence[:80] + '...' if len(target_sequence) > 80 else target_sequence
                            metadata = target_metadata_map.get(normalize_sequence(target_sequence), {})
                            results.append({
                                'target_sequence': display_seq,
                                'UniprotId': metadata.get('UniprotId', ''),
                                'geneName': metadata.get('geneName', ''),
                                'protein_recommendedName': metadata.get('protein_recommendedName', ''),
                                'predicted_affinity': round(float(predicted_affinity), 4)
                            })
                    
                    except Exception as e:
                        # 记录错误但继续处理
                        error_msg = f"Sequence {idx}: {str(e)}"
                        errors.append(error_msg)
                        print(f"Error processing sequence {idx}: {e}")
                        continue

            print(f"Processed {len(results)} sequences successfully, {len(errors)} errors")
            
            if not results:
                error_detail = errors[:3] if errors else []  # 返回前3个错误
                return JsonResponse({
                    'success': False,
                    'message': 'No predictions generated',
                    'errors': error_detail
                }, status=500)

            # 按predicted_affinity从小到大排列
            results.sort(key=lambda item: item['predicted_affinity'])
            top_results = results[:top_n]

            # 清理processed文件夹中的.pt文件
            import shutil
            processed_dir = os.path.join(deepdtagen_path, 'data', 'processed')
            if os.path.exists(processed_dir):
                try:
                    shutil.rmtree(processed_dir)
                    print(f"Cleaned up processed directory: {processed_dir}")
                except Exception as e:
                    print(f"Failed to clean up processed directory: {str(e)}")

            return JsonResponse({
                'success': True,
                'dataset': dataset_name,
                'input_smiles': smiles,
                'top_n': top_n,
                'total_targets': len(results),
                'processed_sequences': len(target_sequences),
                'results': top_results
            })
            
        finally:
            # 恢复原始工作目录
            os.chdir(original_cwd)
        
    except Exception as e:
        import traceback
        logger.error(f'DTA prediction error: {str(e)}\n{traceback.format_exc()}')
        return JsonResponse({
            'success': False,
            'message': f'Error during prediction: {str(e)}'
        }, status=500)


@csrf_exempt
@require_http_methods(["POST"])
def bacpi_dti_prediction(request):
    """
    DTI (Drug-Target Interaction) 预测API
    使用BACPI预训练模型进行交互预测
    对多个靶点序列进行预测，返回按概率从大到小排序的top N结果
    """
    try:
        import json
        import os
        import sys
        import pickle
        import numpy as np
        import pandas as pd

        data = json.loads(request.body)
        smiles = str(data.get('smiles', '')).strip()
        top_n_raw = data.get('top_n', 10)
        
        try:
            top_n = int(top_n_raw)
        except (TypeError, ValueError):
            top_n = 0

        if not smiles:
            return JsonResponse({
                'success': False,
                'message': 'SMILES is required'
            }, status=400)

        if top_n <= 0:
            return JsonResponse({
                'success': False,
                'message': 'Top target count must be a positive integer'
            }, status=400)

        project_root = os.path.dirname(os.path.dirname(__file__))
        bacpi_root = os.path.join(project_root, 'BACPI-master')
        bacpi_code = os.path.join(bacpi_root, 'code')
        checkpoint_path = os.path.join(bacpi_root, 'checkpoint', 'best_model_interaction.pth')
        dataset_dir = os.path.join(bacpi_root, 'datasets', 'interaction', 'human')
        atom_dict_path = os.path.join(dataset_dir, 'atom_dict')
        amino_dict_path = os.path.join(dataset_dir, 'amino_dict')
        target_sequences_path = os.path.join(bacpi_root, 'data', 'interaction', 'human', 'human_target_sequence.xlsx')

        if not os.path.exists(checkpoint_path):
            return JsonResponse({
                'success': False,
                'message': f'BACPI model not found: {checkpoint_path}'
            }, status=500)

        if not os.path.exists(atom_dict_path) or not os.path.exists(amino_dict_path):
            return JsonResponse({
                'success': False,
                'message': 'BACPI dictionaries not found. Please prepare datasets in BACPI-master/datasets/interaction/human.'
            }, status=500)

        if not os.path.exists(target_sequences_path):
            return JsonResponse({
                'success': False,
                'message': f'Target sequences file not found: {target_sequences_path}'
            }, status=500)

        # 确保BACPI code路径在最前面，避免导入冲突
        if bacpi_code in sys.path:
            sys.path.remove(bacpi_code)
        sys.path.insert(0, bacpi_code)

        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
        except Exception as error:
            return JsonResponse({
                'success': False,
                'message': f'RDKit is required for BACPI inference: {error}'
            }, status=500)

        import torch
        
        # 使用importlib显式从BACPI code目录导入
        import importlib.util
        
        utils_spec = importlib.util.spec_from_file_location("bacpi_utils", os.path.join(bacpi_code, "utils.py"))
        bacpi_utils = importlib.util.module_from_spec(utils_spec)
        utils_spec.loader.exec_module(bacpi_utils)
        batch2tensor = bacpi_utils.batch2tensor
        
        data_process_spec = importlib.util.spec_from_file_location("bacpi_data_process", os.path.join(bacpi_code, "data_process.py"))
        bacpi_data_process = importlib.util.module_from_spec(data_process_spec)
        data_process_spec.loader.exec_module(bacpi_data_process)
        create_atoms = bacpi_data_process.create_atoms
        create_ijbonddict = bacpi_data_process.create_ijbonddict
        atom_features = bacpi_data_process.atom_features
        create_adjacency = bacpi_data_process.create_adjacency
        get_fingerprints = bacpi_data_process.get_fingerprints

        # 加载字典
        with open(atom_dict_path, 'rb') as f:
            fingerprint_dict = pickle.load(f)
        with open(amino_dict_path, 'rb') as f:
            word_dict = pickle.load(f)

        # 读取靶点序列数据
        try:
            target_df = pd.read_excel(target_sequences_path)
            if 'target_sequence' not in target_df.columns:
                return JsonResponse({
                    'success': False,
                    'message': 'Invalid target sequences file format'
                }, status=500)
            
            # 过滤空序列
            target_sequences = target_df['target_sequence'].dropna().tolist()
            target_sequences = [seq for seq in target_sequences if seq and len(str(seq).strip()) > 0]
            
        except Exception as error:
            return JsonResponse({
                'success': False,
                'message': f'Failed to load target sequences: {error}'
            }, status=500)

        if not target_sequences:
            return JsonResponse({
                'success': False,
                'message': 'No target sequences available for prediction'
            }, status=500)

        # 验证和预处理SMILES - 使用BACPI的正确方法
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return JsonResponse({
                'success': False,
                'message': 'Invalid SMILES string'
            }, status=400)

        try:
            # 使用BACPI的数据处理方法
            mol = Chem.AddHs(mol)  # 添加氢原子
            atoms = create_atoms(mol)  # 创建原子列表
            i_jbond_dict = create_ijbonddict(mol)  # 创建键连接字典
            
            # 使用radius=2生成atom features（与BACPI训练时一致）
            fingerprints = atom_features(atoms, i_jbond_dict, radius=2)
            adjacency = create_adjacency(mol)
            fp_string = get_fingerprints(mol)
            
        except Exception as e:
            return JsonResponse({
                'success': False,
                'message': f'Failed to process SMILES with BACPI method: {str(e)}'
            }, status=400)

        # 加载模型
        device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        model = torch.load(checkpoint_path, map_location=device, weights_only=False)
        model.to(device)
        model.eval()

        print(f"Processing {len(target_sequences)} target sequences with BACPI...")

        results = []
        errors = []

        # 对每个靶点序列进行预测
        with torch.no_grad():
            for idx, target_sequence in enumerate(target_sequences):
                try:
                    raw_target_sequence = target_sequence
                    sequence = f'-{target_sequence}='
                    ngram = 3
                    words = []
                    skip_sequence = False
                    
                    for i in range(len(sequence) - ngram + 1):
                        token = sequence[i:i + ngram]
                        if token not in word_dict:
                            skip_sequence = True
                            errors.append(f"Sequence {idx}: Unknown token {token}")
                            break
                        words.append(word_dict[token])
                    
                    if skip_sequence:
                        continue

                    # 使用正确的numpy数组格式，不使用dtype=object
                    compounds = np.array([fingerprints])
                    adjacencies = np.array([adjacency])
                    fps = np.array([fp_string])
                    proteins = np.array([np.array(words)])
                    interactions = np.array([[0]])
                    batch_data = [compounds, adjacencies, fps, proteins, interactions]

                    atoms_pad, atoms_mask, adjacencies_pad, batch_fps, amino_pad, amino_mask, _ = batch2tensor(batch_data, device)

                    pred = model(atoms_pad, atoms_mask, adjacencies_pad, amino_pad, amino_mask, batch_fps)
                    probs = torch.softmax(pred, dim=1).cpu().numpy()

                    probability = float(probs[0][1])
                    
                    # 截取前80个字符显示序列
                    display_seq = target_sequence[:80] + '...' if len(target_sequence) > 80 else target_sequence
                    metadata = target_metadata_map.get(raw_target_sequence, target_metadata_map.get(target_sequence, {}))
                    results.append({
                        'target_sequence': display_seq,
                        'UniprotId': metadata.get('UniprotId', ''),
                        'geneName': metadata.get('geneName', ''),
                        'protein_recommendedName': metadata.get('protein_recommendedName', ''),
                        'predicted_score': round(probability, 4)
                    })
                
                except Exception as e:
                    error_msg = f"Sequence {idx}: {str(e)}"
                    errors.append(error_msg)
                    print(f"Error processing sequence {idx}: {e}")
                    continue

        print(f"Processed {len(results)} sequences successfully, {len(errors)} errors")

        if not results:
            error_detail = errors[:3] if errors else []
            return JsonResponse({
                'success': False,
                'message': 'No predictions generated',
                'errors': error_detail
            }, status=500)

        # 按predicted_score从大到小排列
        results.sort(key=lambda item: item['predicted_score'], reverse=True)
        top_results = results[:top_n]

        return JsonResponse({
            'success': True,
            'input_smiles': smiles,
            'top_n': top_n,
            'total_targets': len(results),
            'processed_sequences': len(target_sequences),
            'results': top_results
        })

    except Exception as e:
        import traceback
        logger.error(f'BACPI DTI prediction error: {str(e)}\n{traceback.format_exc()}')
        return JsonResponse({
            'success': False,
            'message': f'Error during prediction: {str(e)}'
        }, status=500)


def process_zhangscore_task(task_id, up_regulated_genes, down_regulated_genes, email, output_file_path):
    """
    后台任务处理函数：执行R脚本并发送邮件
    """
    try:
        # 更新任务状态为处理中
        task = ZhangscoreTask.objects.get(task_id=task_id)
        task.status = 'processing'
        task.save()
        
        # 获取项目根目录
        BASE_DIR = Path(__file__).resolve().parent.parent
        r_script_path = BASE_DIR / 'zhangscore_run.R'
        
        # 检查R脚本是否存在
        if not r_script_path.exists():
            error_msg = f"R script not found: {r_script_path}"
            logger.error(error_msg)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
            send_task_failure_email(email, task_id, error_msg)
            return
        
        # 检查ZhangScore.R是否存在
        zhangscore_r_path = BASE_DIR / 'ZhangScore.R'
        if not zhangscore_r_path.exists():
            error_msg = f"ZhangScore.R not found: {zhangscore_r_path}"
            logger.error(error_msg)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
            send_task_failure_email(email, task_id, error_msg)
            return
        
        # 检查数据文件是否存在（已改为CSV格式以节省内存）
        data_file_path = BASE_DIR / 'data' / 'CIGS.csv'
        if not data_file_path.exists():
            error_msg = f"Data file not found: {data_file_path}"
            logger.error(error_msg)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
            send_task_failure_email(email, task_id, error_msg)
            return
        
        # 查找Rscript命令（优化：优先使用PATH中的Rscript，适合conda环境）
        import platform
        import shutil
        import glob
        
        rscript_cmd = None
        
        # 1. 优先在PATH中查找Rscript（适合conda环境）
        rscript_path = shutil.which('Rscript')
        if rscript_path:
            rscript_cmd = rscript_path
            logger.info(f"Found Rscript in PATH: {rscript_cmd}")
        
        # 2. 如果PATH中未找到，尝试查找conda环境中的Rscript
        if not rscript_cmd:
            # 常见的conda环境路径
            conda_paths = []
            
            # 检查CONDA_PREFIX环境变量
            conda_prefix = os.environ.get('CONDA_PREFIX')
            if conda_prefix:
                conda_paths.append(conda_prefix)
            
            # 检查CONDA环境变量
            conda_env = os.environ.get('CONDA_DEFAULT_ENV')
            if conda_env:
                conda_base = os.environ.get('CONDA_BASE') or os.environ.get('CONDA')
                if conda_base:
                    conda_paths.append(os.path.join(conda_base, 'envs', conda_env))
            
            # 常见的conda安装路径
            home_dir = os.path.expanduser('~')
            common_conda_paths = [
                os.path.join(home_dir, 'anaconda3'),
                os.path.join(home_dir, 'miniconda3'),
                os.path.join(home_dir, 'conda'),
                '/opt/conda',
                '/usr/local/conda',
                '/home/conda',
            ]
            conda_paths.extend(common_conda_paths)
            
            # 在conda环境中查找Rscript
            for conda_path in conda_paths:
                if not conda_path or not os.path.exists(conda_path):
                    continue
                
                # 查找bin目录中的Rscript
                possible_rscript = os.path.join(conda_path, 'bin', 'Rscript')
                if os.path.exists(possible_rscript):
                    rscript_cmd = possible_rscript
                    logger.info(f"Found Rscript in conda environment: {rscript_cmd}")
                    break
                
                # 如果是Windows，查找bin目录中的Rscript.exe
                if platform.system() == 'Windows':
                    possible_rscript_exe = os.path.join(conda_path, 'bin', 'Rscript.exe')
                    if os.path.exists(possible_rscript_exe):
                        rscript_cmd = possible_rscript_exe
                        logger.info(f"Found Rscript.exe in conda environment: {rscript_cmd}")
                        break
                
                # 递归搜索conda目录
                try:
                    for root, dirs, files in os.walk(conda_path):
                        # 限制搜索深度，避免搜索整个文件系统
                        depth = root[len(conda_path):].count(os.sep)
                        if depth > 3:
                            dirs[:] = []  # 不继续深入
                            continue
                        
                        if 'Rscript' in files or 'Rscript.exe' in files:
                            found_path = os.path.join(root, 'Rscript.exe' if platform.system() == 'Windows' and 'Rscript.exe' in files else 'Rscript')
                            if os.path.exists(found_path):
                                rscript_cmd = found_path
                                logger.info(f"Found Rscript in conda environment (recursive search): {rscript_cmd}")
                                break
                    if rscript_cmd:
                        break
                except (OSError, PermissionError):
                    continue
        
        # 3. 如果仍未找到，检查settings中是否配置了RSCRIPT_PATH（可选配置）
        if not rscript_cmd and hasattr(settings, 'RSCRIPT_PATH') and settings.RSCRIPT_PATH:
            rscript_path = Path(settings.RSCRIPT_PATH)
            if rscript_path.exists():
                rscript_cmd = str(rscript_path)
                logger.info(f"Using Rscript from settings.RSCRIPT_PATH: {rscript_cmd}")
            else:
                logger.warning(f"RSCRIPT_PATH in settings not found: {settings.RSCRIPT_PATH}")
                # 如果配置的路径不存在，尝试在配置路径的父目录中搜索（仅Windows）
                if platform.system() == 'Windows':
                    config_dir = rscript_path.parent.parent if rscript_path.parent.name in ['bin', 'x64'] else rscript_path.parent
                    if config_dir.exists():
                        # 在配置目录中递归搜索Rscript.exe
                        for root, dirs, files in os.walk(str(config_dir)):
                            if 'Rscript.exe' in files:
                                found_path = os.path.join(root, 'Rscript.exe')
                                if os.path.exists(found_path):
                                    rscript_cmd = found_path
                                    logger.info(f"Found Rscript near configured path: {rscript_cmd}")
                                    break
        
        # 4. 如果仍未找到，在Windows上搜索常见安装路径（仅Windows，Linux/Mac应该已经在PATH中）
        if not rscript_cmd and platform.system() == 'Windows':
            search_paths = [
                r'C:\Program Files\R',
                r'C:\Program Files (x86)\R',
                os.path.expanduser(r'~\AppData\Local\Programs\R'),
                r'D:\Program Files\R',
            ]
            
            for base_path in search_paths:
                if os.path.exists(base_path):
                    # 查找所有R版本目录或直接查找bin目录
                    if os.path.exists(os.path.join(base_path, 'bin', 'Rscript.exe')):
                        rscript_exe = os.path.join(base_path, 'bin', 'Rscript.exe')
                        if os.path.exists(rscript_exe):
                            rscript_cmd = rscript_exe
                            logger.info(f"Found Rscript at: {rscript_cmd}")
                            break
                    
                    # 查找R-*目录
                    try:
                        r_dirs = [d for d in os.listdir(base_path) if os.path.isdir(os.path.join(base_path, d)) and d.startswith('R-')]
                        for r_dir in r_dirs:
                            # 尝试多个可能的路径
                            possible_paths = [
                                os.path.join(base_path, r_dir, 'bin', 'Rscript.exe'),
                                os.path.join(base_path, r_dir, 'bin', 'x64', 'Rscript.exe'),
                                os.path.join(base_path, r_dir, 'bin', 'i386', 'Rscript.exe'),
                            ]
                            for rscript_exe in possible_paths:
                                if os.path.exists(rscript_exe):
                                    rscript_cmd = rscript_exe
                                    logger.info(f"Found Rscript at: {rscript_cmd}")
                                    break
                            if rscript_cmd:
                                break
                    except (OSError, PermissionError):
                        continue
                    if rscript_cmd:
                        break
            
            # 如果还是没找到，尝试使用通配符搜索
            if not rscript_cmd:
                patterns = [
                    r'C:\Program Files\R\R-*\bin\Rscript.exe',
                    r'C:\Program Files (x86)\R\R-*\bin\Rscript.exe',
                    r'D:\*\R-*\bin\Rscript.exe',
                    r'D:\*\R-*\bin\x64\Rscript.exe',
                ]
                for pattern in patterns:
                    matches = glob.glob(pattern)
                    if matches:
                        # 选择最新的版本
                        rscript_cmd = sorted(matches, reverse=True)[0]
                        logger.info(f"Found Rscript using pattern: {rscript_cmd}")
                        break
        
        # 5. 如果仍未找到，返回错误（提供详细的诊断信息）
        if not rscript_cmd:
            configured_path = getattr(settings, 'RSCRIPT_PATH', None) if hasattr(settings, 'RSCRIPT_PATH') else None
            
            # 收集诊断信息
            diagnostic_info = []
            diagnostic_info.append(f"System: {platform.system()}")
            diagnostic_info.append(f"PATH: {os.environ.get('PATH', 'Not set')[:200]}...")
            
            conda_prefix = os.environ.get('CONDA_PREFIX')
            if conda_prefix:
                diagnostic_info.append(f"CONDA_PREFIX: {conda_prefix}")
            else:
                diagnostic_info.append("CONDA_PREFIX: Not set")
            
            conda_env = os.environ.get('CONDA_DEFAULT_ENV')
            if conda_env:
                diagnostic_info.append(f"CONDA_DEFAULT_ENV: {conda_env}")
            
            error_msg = "Rscript command not found.\n\n"
            error_msg += "Diagnostic information:\n" + "\n".join(diagnostic_info) + "\n\n"
            
            if configured_path:
                error_msg += f"Configured RSCRIPT_PATH in settings.py: {configured_path}\n"
                error_msg += f"This path exists: {Path(configured_path).exists()}\n\n"
            
            error_msg += "Please do one of the following:\n"
            error_msg += "1. For conda environments:\n"
            error_msg += "   - Activate your conda environment: conda activate <env_name>\n"
            error_msg += "   - Install R: conda install -c conda-forge r-base\n"
            error_msg += "   - Verify: which Rscript (Linux/Mac) or where Rscript (Windows)\n"
            error_msg += "2. Set RSCRIPT_PATH in settings.py to the full path of Rscript\n"
            
            if platform.system() == 'Windows':
                error_msg += "   Example: RSCRIPT_PATH = r'C:\\Program Files\\R\\R-4.3.0\\bin\\Rscript.exe'\n"
                error_msg += "   Or conda: RSCRIPT_PATH = r'C:\\Users\\<user>\\anaconda3\\envs\\<env>\\bin\\Rscript.exe'\n"
            else:
                error_msg += "   Example: RSCRIPT_PATH = '/usr/bin/Rscript'\n"
                error_msg += "   Or conda: RSCRIPT_PATH = '/home/<user>/anaconda3/envs/<env>/bin/Rscript'\n"
            
            logger.error(error_msg)
            task.status = 'failed'
            task.error_message = error_msg[:1000]  # 限制长度
            task.save()
            
            # 发送更友好的错误邮件
            user_error_msg = (
                "Rscript command not found. This usually means:\n"
                "1. R is not installed in your conda environment, OR\n"
                "2. The conda environment is not activated, OR\n"
                "3. RSCRIPT_PATH is not configured in settings.py\n\n"
                "Solution: Install R in your conda environment:\n"
                "  conda install -c conda-forge r-base\n"
                "Or configure RSCRIPT_PATH in settings.py with the full path to Rscript."
            )
            send_task_failure_email(email, task_id, user_error_msg)
            return
        
        # 准备R命令
        r_command = [
            rscript_cmd,
            str(r_script_path),
            up_regulated_genes,
            down_regulated_genes,
            str(output_file_path)
        ]
        
        logger.info(f"Executing R command: {' '.join(r_command)}")
        logger.info(f"Working directory: {BASE_DIR}")
        
        # 执行R脚本
        try:
            if platform.system() == 'Windows':
                process = subprocess.Popen(
                    r_command,
                    cwd=str(BASE_DIR),
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    creationflags=subprocess.CREATE_NO_WINDOW,
                    shell=False
                )
            else:
                process = subprocess.Popen(
                    r_command,
                    cwd=str(BASE_DIR),
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    start_new_session=True
                )
        except FileNotFoundError as e:
            error_msg = f"Rscript command not found. Please ensure R is installed. Error: {str(e)}"
            logger.error(error_msg)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
            send_task_failure_email(email, task_id, error_msg)
            return
        except Exception as e:
            error_msg = f"Error starting R script: {str(e)}"
            logger.error(error_msg)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
            send_task_failure_email(email, task_id, error_msg)
            return
        
        # 等待进程完成
        try:
            stdout, stderr = process.communicate(timeout=28800)  # 8小时超时
        except subprocess.TimeoutExpired:
            process.kill()
            error_msg = "R script execution timeout (exceeded 8 hours)"
            logger.error(error_msg)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
            send_task_failure_email(email, task_id, error_msg)
            return
        
        # 检查执行结果
        if process.returncode != 0:
            stdout_text = stdout.decode('utf-8', errors='ignore') if stdout else ''
            stderr_text = stderr.decode('utf-8', errors='ignore') if stderr else ''
            
            # 组合错误信息
            error_msg = f"R script execution failed (return code: {process.returncode})"
            if stderr_text:
                error_msg += f"\nError output: {stderr_text}"
            if stdout_text:
                error_msg += f"\nStandard output: {stdout_text}"
            
            logger.error(f"R script execution failed: {error_msg}")
            logger.error(f"Command: {' '.join(r_command)}")
            logger.error(f"Working directory: {BASE_DIR}")
            
            # 更新任务状态为失败
            task.status = 'failed'
            task.error_message = error_msg[:1000]  # 限制长度
            task.save()
            
            # 发送失败邮件（只发送主要错误信息）
            main_error = stderr_text if stderr_text else f"Return code: {process.returncode}"
            send_task_failure_email(email, task_id, main_error[:500])
            return
        
        # 检查输出文件是否存在
        if not Path(output_file_path).exists():
            error_msg = "Result file was not generated"
            logger.error(f"Result file not found: {output_file_path}")
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
            send_task_failure_email(email, task_id, error_msg)
            return
        
        # 更新任务状态为完成
        task.status = 'completed'
        task.output_file = str(output_file_path)
        task.completed_at = timezone.now()
        task.save()
        
        # 发送成功邮件（包含结果文件）
        send_task_success_email(email, task_id, output_file_path, up_regulated_genes, down_regulated_genes)
        
        logger.info(f"Zhangscore task completed successfully: task_id={task_id}")
        
    except ZhangscoreTask.DoesNotExist:
        logger.error(f"Task not found: {task_id}")
    except Exception as e:
        logger.error(f"Error processing zhangscore task {task_id}: {str(e)}")
        try:
            task = ZhangscoreTask.objects.get(task_id=task_id)
            task.status = 'failed'
            task.error_message = str(e)
            task.save()
            send_task_failure_email(email, task_id, str(e))
        except:
            pass


def send_task_success_email(email, task_id, output_file_path, up_genes, down_genes):
    """
    发送任务成功邮件，包含Excel结果附件
    """
    try:
        import pandas as pd

        subject = 'NatActome - Zhangscore Query Results Ready'
        
        # 构建邮件正文
        body = f"""
Dear User,

Your Zhangscore query has been completed successfully!

Task ID: {task_id}
Up-regulated genes: {up_genes if up_genes else 'None'}
Down-regulated genes: {down_genes if down_genes else 'None'}

The results file is attached to this email as an Excel workbook. The file contains:
- sig_id (sample_id)
- NP_Id
- cell_name
- pert_dose
- pert_time
- Score
- pValue
- pAdjValue

Thank you for using NatActome!

Best regards,
NatActome Team
        """
        
        # 创建邮件对象
        email_msg = EmailMessage(
            subject=subject,
            body=body.strip(),
            from_email=settings.DEFAULT_FROM_EMAIL,
            to=[email]
        )
        
        # 将JSON结果转换为Excel并作为附件发送
        if Path(output_file_path).exists():
            with open(output_file_path, 'r', encoding='utf-8') as f:
                results_data = json.load(f)

            if isinstance(results_data, dict):
                results_df = pd.DataFrame(results_data.get('results', []))
            else:
                results_df = pd.DataFrame(results_data)

            if not results_df.empty:
                # 补充样本元信息
                perturbagen_path = Path(__file__).resolve().parent.parent / 'data' / 'Perturbagen.xlsx'
                metadata_df = pd.read_excel(perturbagen_path, dtype=str) if perturbagen_path.exists() else pd.DataFrame()
                if not metadata_df.empty and 'Sig_Id' in metadata_df.columns:
                    metadata_df = metadata_df[['Sig_Id', 'NP_Id', 'cell_name', 'pert_dose', 'pert_time']].copy()
                    metadata_df.columns = ['sig_id', 'NP_Id', 'cell_name', 'pert_dose', 'pert_time']
                    results_df['sample_id'] = results_df['sample_id'].astype(str)
                    metadata_df['sig_id'] = metadata_df['sig_id'].astype(str)
                    results_df = results_df.merge(metadata_df, how='left', left_on='sample_id', right_on='sig_id')
                else:
                    results_df['sig_id'] = results_df.get('sample_id')
                    for col in ['NP_Id', 'cell_name', 'pert_dose', 'pert_time']:
                        if col not in results_df.columns:
                            results_df[col] = ''

                if 'sample_id' in results_df.columns and 'sig_id' not in results_df.columns:
                    results_df['sig_id'] = results_df['sample_id']

                output_columns = ['sig_id', 'NP_Id', 'cell_name', 'pert_dose', 'pert_time', 'Score', 'pValue', 'pAdjValue']
                if 'Score' not in results_df.columns and 'score' in results_df.columns:
                    results_df['Score'] = results_df['score']
                if 'pValue' not in results_df.columns and 'pvalue' in results_df.columns:
                    results_df['pValue'] = results_df['pvalue']
                if 'pAdjValue' not in results_df.columns and 'padjvalue' in results_df.columns:
                    results_df['pAdjValue'] = results_df['padjvalue']

                for col in output_columns:
                    if col not in results_df.columns:
                        results_df[col] = ''

                results_df = results_df[output_columns]
                if 'Score' in results_df.columns:
                    results_df['Score'] = pd.to_numeric(results_df['Score'], errors='coerce')
                    results_df = results_df.sort_values(by='Score', ascending=False, na_position='last')
                    results_df['Score'] = results_df['Score'].astype(object).where(results_df['Score'].notna(), '')

                excel_buffer = io.BytesIO()
                with pd.ExcelWriter(excel_buffer, engine='openpyxl') as writer:
                    results_df.to_excel(writer, index=False, sheet_name='Zhangscore Results')
                excel_buffer.seek(0)
                email_msg.attach(
                    f'zhangscore_results_{task_id}.xlsx',
                    excel_buffer.read(),
                    'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet'
                )
        
        # 发送邮件
        email_msg.send()
        logger.info(f"Success email sent to {email} for task {task_id}")
        
    except Exception as e:
        logger.error(f"Error sending success email to {email}: {str(e)}")


def send_task_failure_email(email, task_id, error_message):
    """
    发送任务失败邮件
    """
    try:
        subject = 'NatActome - Zhangscore Query Failed'
        
        body = f"""
Dear User,

Unfortunately, your Zhangscore query has failed.

Task ID: {task_id}
Error: {error_message}

Please check your input and try again. If the problem persists, please contact us.

Thank you for using NatActome!

Best regards,
NatActome Team
        """
        
        email_msg = EmailMessage(
            subject=subject,
            body=body.strip(),
            from_email=settings.DEFAULT_FROM_EMAIL,
            to=[email]
        )
        
        email_msg.send()
        logger.info(f"Failure email sent to {email} for task {task_id}")
        
    except Exception as e:
        logger.error(f"Error sending failure email to {email}: {str(e)}")


@csrf_exempt
@require_http_methods(["POST"])
def zhangscore_query(request):
    """
    Zhangscore Query API视图
    处理用户提交的基因签名查询请求
    """
    try:
        # 解析JSON请求数据
        data = json.loads(request.body)
        
        up_regulated_genes = data.get('up_regulated_genes', '').strip()
        down_regulated_genes = data.get('down_regulated_genes', '').strip()
        email = data.get('email', '').strip()
        captcha = data.get('captcha', '').strip()
        captcha_expected = data.get('captcha_expected', '').strip()
        
        # 验证必填字段
        if not up_regulated_genes and not down_regulated_genes:
            return JsonResponse({
                'success': False,
                'message': 'Please enter at least one up-regulated or down-regulated gene.'
            }, status=400)
        
        if not email:
            return JsonResponse({
                'success': False,
                'message': 'Email address is required.'
            }, status=400)
        
        # 验证邮箱格式
        email_pattern = r'^[a-zA-Z0-9._%+-]+@[a-zA-Z0-9.-]+\.[a-zA-Z]{2,}$'
        if not re.match(email_pattern, email):
            return JsonResponse({
                'success': False,
                'message': 'Invalid email address format.'
            }, status=400)
        
        # 验证验证码（这里简化处理，实际应该从session中获取）
        if not captcha or captcha.upper() != captcha_expected.upper():
            return JsonResponse({
                'success': False,
                'message': 'Captcha verification failed. Please check and try again.'
            }, status=400)
        
        # 获取项目根目录
        BASE_DIR = Path(__file__).resolve().parent.parent
        
        # 构建R脚本路径
        r_script_path = BASE_DIR / 'zhangscore_run.R'
        
        # 检查R脚本是否存在
        if not r_script_path.exists():
            logger.error(f"R script not found: {r_script_path}")
            return JsonResponse({
                'success': False,
                'message': 'Server configuration error: R script not found.'
            }, status=500)
        
        # 创建任务ID
        task_id = str(uuid.uuid4())
        
        # 创建临时输出文件
        output_dir = BASE_DIR / 'temp_results'
        output_dir.mkdir(exist_ok=True)
        output_file = output_dir / f'zhangscore_{task_id}.json'
        
        # 创建任务记录
        try:
            task = ZhangscoreTask.objects.create(
                task_id=task_id,
                email=email,
                up_regulated_genes=up_regulated_genes if up_regulated_genes else None,
                down_regulated_genes=down_regulated_genes if down_regulated_genes else None,
                status='pending',
                output_file=str(output_file)
            )
        except Exception as e:
            logger.error(f"Error creating task record: {str(e)}")
            import traceback
            logger.error(traceback.format_exc())
            return JsonResponse({
                'success': False,
                'message': f'Error creating task: {str(e)}. Please try again.'
            }, status=500)
        
        # 启动后台任务线程
        try:
            task_thread = threading.Thread(
                target=process_zhangscore_task,
                args=(task_id, up_regulated_genes, down_regulated_genes, email, output_file),
                daemon=True
            )
            task_thread.start()
            
            logger.info(f"Zhangscore query submitted: task_id={task_id}, email={email}")
            
            return JsonResponse({
                'success': True,
                'message': 'Your query has been submitted successfully. The calculation will take about 3-4 hours. You will receive an email notification when the results are ready.',
                'task_id': task_id
            })
            
        except Exception as e:
            logger.error(f"Error starting background task: {str(e)}")
            # 更新任务状态为失败
            try:
                task.status = 'failed'
                task.error_message = str(e)
                task.save()
            except:
                pass
            return JsonResponse({
                'success': False,
                'message': f'Error starting calculation: {str(e)}'
            }, status=500)
            
    except json.JSONDecodeError:
        return JsonResponse({
            'success': False,
            'message': 'Invalid JSON data.'
        }, status=400)
    except Exception as e:
        logger.error(f"Unexpected error in zhangscore_query: {str(e)}")
        return JsonResponse({
            'success': False,
            'message': 'An unexpected error occurred. Please try again later.'
        }, status=500)


# ==================== DTA Prediction Task Functions ====================

def process_dta_task(task_id, smiles, dataset_name, conditional_affinity, top_n):
    """
    DTA预测后台任务处理函数
    """
    try:
        # 更新任务状态为处理中
        task = DTAPredictionTask.objects.get(task_id=task_id)
        task.status = 'processing'
        task.save()
        
        logger.info(f"Starting DTA prediction task: {task_id}")
        
        # 导入必要的模块
        import sys
        import os
        
        # 获取项目根目录和DeepDTAGen路径
        project_root = os.path.dirname(os.path.dirname(__file__))
        deepdtagen_path = os.path.join(project_root, 'DeepDTAGen')
        
        # 添加DeepDTAGen到Python路径
        if deepdtagen_path not in sys.path:
            sys.path.insert(0, deepdtagen_path)
        
        # 切换到DeepDTAGen目录
        original_cwd = os.getcwd()
        try:
            os.chdir(deepdtagen_path)
            
            import torch
            import pickle
            import pandas as pd
            import warnings
            from rdkit import RDLogger
            from required_files_for_demo.demo_utils import process_latent_a, collate
            from required_files_for_demo.model_aff import DeepDTAGen
            
            # 禁用RDKit警告
            RDLogger.DisableLog('rdApp.*')
            warnings.filterwarnings('ignore')
            
            # 设置设备
            device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
            
            # 路径设置
            model_path = f'models/deepdtagen_model_{dataset_name}.pth'
            tokenizer_path = f'data/{dataset_name}_tokenizer.pkl'
            target_sequences_path = f'data/{dataset_name}_target_sequences.csv'
            
            # 检查文件
            if not os.path.exists(model_path):
                raise Exception(f'Model file not found: {model_path}')
            if not os.path.exists(tokenizer_path):
                raise Exception(f'Tokenizer file not found: {tokenizer_path}')
            if not os.path.exists(target_sequences_path):
                raise Exception(f'Target sequences file not found: {target_sequences_path}')
            
            # 加载tokenizer
            with open(tokenizer_path, 'rb') as f:
                tokenizer = pickle.load(f)
            
            # 加载模型
            model = DeepDTAGen(tokenizer)
            model.load_state_dict(torch.load(model_path, map_location=device, weights_only=False))
            model.to(device)
            model.eval()
            
            # 读取靶点序列数据并从 DeepDTAGen 数据集中匹配元信息
            target_df = pd.read_csv(target_sequences_path)
            if 'target_sequence' not in target_df.columns:
                raise Exception('Invalid target sequences file format')

            def normalize_sequence(value):
                if pd.isna(value):
                    return ''
                return re.sub(r'\s+', '', str(value)).strip().upper()

            dataset_metadata_files = [
                os.path.join(deepdtagen_path, 'data', 'bindingdb_target_sequences.csv'),
                os.path.join(deepdtagen_path, 'data', 'davis_target_sequences.csv'),
                os.path.join(deepdtagen_path, 'data', 'kiba_target_sequences.csv'),
            ]
            target_metadata_map = {}
            for metadata_file in dataset_metadata_files:
                if not os.path.exists(metadata_file):
                    continue
                metadata_df = pd.read_csv(metadata_file)
                if 'target_sequence' not in metadata_df.columns:
                    continue
                for col in ['UniprotId', 'geneName', 'protein_recommendedName']:
                    if col not in metadata_df.columns:
                        metadata_df[col] = ''
                for _, row in metadata_df.iterrows():
                    sequence = normalize_sequence(row.get('target_sequence', ''))
                    if not sequence or sequence.lower() == 'nan':
                        continue
                    target_metadata_map[sequence] = {
                        'UniprotId': '' if pd.isna(row.get('UniprotId')) else str(row.get('UniprotId')).strip(),
                        'geneName': '' if pd.isna(row.get('geneName')) else str(row.get('geneName')).strip(),
                        'protein_recommendedName': '' if pd.isna(row.get('protein_recommendedName')) else str(row.get('protein_recommendedName')).strip(),
                    }

            target_sequences = target_df['target_sequence'].dropna().tolist()
            target_sequences = [seq for seq in target_sequences if seq and len(str(seq).strip()) > 0]

            if not target_sequences:
                raise Exception('No target sequences available for prediction')
            
            logger.info(f"Processing {len(target_sequences)} target sequences for {dataset_name}...")
            
            results = []
            
            with torch.no_grad():
                for idx, target_sequence in enumerate(target_sequences):
                    try:
                        test_data = process_latent_a(smiles, target_sequence)
                        test_loader = torch.utils.data.DataLoader(
                            test_data,
                            batch_size=1,
                            shuffle=False,
                            collate_fn=collate
                        )
                        
                        predicted_affinity = None
                        for batch in test_loader:
                            batch = batch.to(device)
                            predictions = model(batch)
                            predicted_affinity = predictions.item() if isinstance(predictions, torch.Tensor) else float(predictions)
                            break
                        
                        if predicted_affinity is not None:
                            display_seq = target_sequence[:80] + '...' if len(target_sequence) > 80 else target_sequence
                            metadata = target_metadata_map.get(normalize_sequence(target_sequence), {})
                            results.append({
                                'target_sequence': display_seq,
                                'UniprotId': metadata.get('UniprotId', ''),
                                'geneName': metadata.get('geneName', ''),
                                'protein_recommendedName': metadata.get('protein_recommendedName', ''),
                                'predicted_affinity': round(float(predicted_affinity), 4)
                            })
                    
                    except Exception as e:
                        logger.warning(f"Error processing sequence {idx}: {e}")
                        continue
            
            logger.info(f"Processed {len(results)} sequences successfully")
            
            if not results:
                raise Exception('No predictions generated')
            
            # 按predicted_affinity从小到大排列
            results.sort(key=lambda item: item['predicted_affinity'])
            top_results = results[:top_n]
            
            # 清理processed文件夹
            import shutil
            processed_dir = os.path.join(deepdtagen_path, 'data', 'processed')
            if os.path.exists(processed_dir):
                try:
                    shutil.rmtree(processed_dir)
                except Exception as e:
                    logger.warning(f"Failed to clean up processed directory: {str(e)}")
            
            # 保存结果
            result_json = json.dumps({
                'success': True,
                'dataset': dataset_name,
                'input_smiles': smiles,
                'top_n': top_n,
                'total_targets': len(results),
                'processed_sequences': len(target_sequences),
                'results': top_results
            })
            
            task.result_data = result_json
            task.status = 'completed'
            task.completed_at = timezone.now()
            task.save()
            
            logger.info(f"DTA prediction task completed: {task_id}")
            
        finally:
            os.chdir(original_cwd)
    
    except Exception as e:
        import traceback
        error_msg = f"Error during DTA prediction: {str(e)}"
        logger.error(f"{error_msg}\n{traceback.format_exc()}")
        
        try:
            task = DTAPredictionTask.objects.get(task_id=task_id)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
        except:
            pass


@csrf_exempt
@require_http_methods(["POST"])
def dta_prediction_submit(request):
    """
    DTA预测任务提交API
    """
    try:
        data = json.loads(request.body)
        
        dataset_name = data.get('dataset', 'bindingdb').lower()
        smiles = data.get('smiles', '').strip()
        conditional_affinity = float(data.get('conditional_affinity', 6.0))
        top_n = int(data.get('top_n', 10))
        
        # 验证输入
        if not smiles:
            return JsonResponse({
                'success': False,
                'message': 'SMILES is required'
            }, status=400)
        
        if top_n <= 0:
            return JsonResponse({
                'success': False,
                'message': 'Top target count must be a positive integer'
            }, status=400)
        
        if dataset_name not in ['bindingdb', 'davis', 'kiba']:
            return JsonResponse({
                'success': False,
                'message': 'Invalid dataset. Must be one of: bindingdb, davis, kiba'
            }, status=400)
        
        # 创建任务ID
        task_id = str(uuid.uuid4())
        
        # 创建任务记录
        task = DTAPredictionTask.objects.create(
            task_id=task_id,
            smiles=smiles,
            dataset_name=dataset_name,
            conditional_affinity=conditional_affinity,
            top_n=top_n,
            status='pending'
        )
        
        # 启动后台任务线程
        task_thread = threading.Thread(
            target=process_dta_task,
            args=(task_id, smiles, dataset_name, conditional_affinity, top_n),
            daemon=True
        )
        task_thread.start()
        
        logger.info(f"DTA prediction task submitted: {task_id}")
        
        return JsonResponse({
            'success': True,
            'task_id': task_id,
            'message': 'Your prediction task has been submitted successfully.'
        })
    
    except Exception as e:
        logger.error(f"Error submitting DTA prediction task: {str(e)}")
        return JsonResponse({
            'success': False,
            'message': f'Error submitting task: {str(e)}'
        }, status=500)


@csrf_exempt
@require_http_methods(["GET"])
def check_dta_task_status(request, task_id):
    """
    检查DTA任务状态API
    """
    try:
        task = DTAPredictionTask.objects.get(task_id=task_id)
        
        response_data = {
            'task_id': task.task_id,
            'status': task.status,
            'created_at': task.created_at.isoformat(),
        }
        
        if task.status == 'completed' and task.result_data:
            response_data['result'] = json.loads(task.result_data)
        elif task.status == 'failed':
            response_data['error'] = task.error_message
        
        return JsonResponse(response_data)
    
    except DTAPredictionTask.DoesNotExist:
        return JsonResponse({
            'error': 'Task not found'
        }, status=404)
    except Exception as e:
        logger.error(f"Error checking DTA task status: {str(e)}")
        return JsonResponse({
            'error': str(e)
        }, status=500)


@csrf_exempt
@require_http_methods(["POST"])
def send_task_email(request):
    """
    发送任务链接到用户邮箱API
    """
    try:
        import json
        from django.core.mail import send_mail
        from django.conf import settings
        
        # 解析JSON数据
        data = json.loads(request.body)
        user_email = data.get('email', '').strip()
        task_id = data.get('task_id', '')
        task_type = data.get('task_type', 'DTA')
        task_link = data.get('task_link', '')
        
        # 验证邮箱
        if not user_email:
            return JsonResponse({
                'success': False,
                'error': 'Email address is required'
            }, status=400)
        
        # 准备邮件内容
        subject = f"NatActome - Your {task_type} Prediction Task Link"
        message = f"""Hello,

Your {task_type} prediction task is being processed on NatActome.

Task Information:
- Task ID: {task_id}
- Task Type: {task_type}
- Task Link: {task_link}

You can use the above link to check your task status and view results once the analysis is complete.

Please note: Your results will be retained on the NatActome platform for 30 days, after which they will be automatically removed.

Best regards,
NatActome Team
"""
        
        # 验证邮件配置
        if not hasattr(settings, 'EMAIL_HOST_USER') or not settings.EMAIL_HOST_USER:
            logger.warning("EMAIL_HOST_USER is not configured")
            return JsonResponse({
                'success': False,
                'error': 'Email service is not configured'
            }, status=500)
        
        # 发送邮件
        send_mail(
            subject,
            message,
            from_email=settings.EMAIL_HOST_USER,
            recipient_list=[user_email],
            fail_silently=False
        )
        
        return JsonResponse({
            'success': True,
            'message': 'Email sent successfully'
        })
        
    except json.JSONDecodeError:
        return JsonResponse({
            'success': False,
            'error': 'Invalid JSON data'
        }, status=400)
    except Exception as e:
        logger.error(f"Error sending task email: {str(e)}", exc_info=True)
        return JsonResponse({
            'success': False,
            'error': 'Failed to send email'
        }, status=500)


def dta_prediction_waiting(request, task_id):
    """
    DTA预测等待页面视图
    """
    context = {
        'task_id': task_id,
        'task_type': 'DTA',
        'check_url': f'/natactome/api/check-dta-task/{task_id}/',
        'result_url': f'/natactome/dta-prediction-result/{task_id}/'
    }
    return render(request, 'prediction_waiting.html', context)


def dta_prediction_result(request, task_id):
    """
    DTA预测结果页面视图
    """
    try:
        task = DTAPredictionTask.objects.get(task_id=task_id)
        
        if task.status == 'completed' and task.result_data:
            result = json.loads(task.result_data)
            context = {
                'task_id': task_id,
                'task_type': 'DTA',
                'status': 'completed',
                'result': result
            }
        elif task.status == 'failed':
            context = {
                'task_id': task_id,
                'task_type': 'DTA',
                'status': 'failed',
                'error': task.error_message
            }
        else:
            context = {
                'task_id': task_id,
                'task_type': 'DTA',
                'status': task.status
            }
        
        return render(request, 'prediction_result.html', context)
    
    except DTAPredictionTask.DoesNotExist:
        return render(request, 'prediction_result.html', {
            'task_id': task_id,
            'task_type': 'DTA',
            'status': 'not_found',
            'error': 'Task not found'
        })


# ==================== DTI Prediction Task Functions ====================

def process_dti_task(task_id, smiles, top_n):
    """
    DTI预测后台任务处理函数
    """
    try:
        # 更新任务状态为处理中
        task = DTIPredictionTask.objects.get(task_id=task_id)
        task.status = 'processing'
        task.save()
        
        logger.info(f"Starting DTI prediction task: {task_id}")
        
        import os
        import sys
        import pickle
        import numpy as np
        import pandas as pd
        
        project_root = os.path.dirname(os.path.dirname(__file__))
        bacpi_root = os.path.join(project_root, 'BACPI-master')
        bacpi_code = os.path.join(bacpi_root, 'code')
        checkpoint_path = os.path.join(bacpi_root, 'checkpoint', 'best_model_interaction.pth')
        data_dir = os.path.join(bacpi_root, 'data', 'interaction', 'human')
        dataset_dir = os.path.join(bacpi_root, 'datasets', 'interaction', 'human')
        atom_dict_path = os.path.join(dataset_dir, 'atom_dict')
        amino_dict_path = os.path.join(dataset_dir, 'amino_dict')
        if not os.path.exists(atom_dict_path):
            atom_dict_path = os.path.join(data_dir, 'atom_dict.pkl')
        if not os.path.exists(amino_dict_path):
            amino_dict_path = os.path.join(data_dir, 'word_dict.pkl')
        target_sequences_path = os.path.join(data_dir, 'human_target_sequence.xlsx')
        interaction_data_path = os.path.join(data_dir, 'data.txt')
        
        # 检查文件
        if not os.path.exists(checkpoint_path):
            raise Exception(f'BACPI model not found: {checkpoint_path}')
        if not os.path.exists(atom_dict_path) or not os.path.exists(amino_dict_path):
            raise Exception('BACPI dictionaries not found')
        
        # 确保BACPI code路径在最前面
        if bacpi_code in sys.path:
            sys.path.remove(bacpi_code)
        sys.path.insert(0, bacpi_code)
        
        from rdkit import Chem
        import torch
        import importlib.util
        
        # 导入BACPI模块
        utils_spec = importlib.util.spec_from_file_location("bacpi_utils", os.path.join(bacpi_code, "utils.py"))
        bacpi_utils = importlib.util.module_from_spec(utils_spec)
        utils_spec.loader.exec_module(bacpi_utils)
        batch2tensor = bacpi_utils.batch2tensor
        
        data_process_spec = importlib.util.spec_from_file_location("bacpi_data_process", os.path.join(bacpi_code, "data_process.py"))
        bacpi_data_process = importlib.util.module_from_spec(data_process_spec)
        data_process_spec.loader.exec_module(bacpi_data_process)
        create_atoms = bacpi_data_process.create_atoms
        create_ijbonddict = bacpi_data_process.create_ijbonddict
        atom_features = bacpi_data_process.atom_features
        create_adjacency = bacpi_data_process.create_adjacency
        get_fingerprints = bacpi_data_process.get_fingerprints
        
        # 加载字典
        with open(atom_dict_path, 'rb') as f:
            fingerprint_dict = pickle.load(f)
        with open(amino_dict_path, 'rb') as f:
            word_dict = pickle.load(f)
        
        # 读取靶点序列数据并建立 sequence -> metadata 映射
        def normalize_sequence(value):
            if pd.isna(value):
                return ''
            return re.sub(r'\s+', '', str(value)).strip().upper()

        target_metadata_map = {}
        if os.path.exists(target_sequences_path):
            target_df = pd.read_excel(target_sequences_path)
            if 'target_sequence' not in target_df.columns:
                raise Exception('Invalid target sequences file format')
            for col in ['UniprotId', 'geneName', 'protein_recommendedName']:
                if col not in target_df.columns:
                    target_df[col] = ''
            target_df['target_sequence'] = target_df['target_sequence'].astype(str).str.strip()
            for _, row in target_df.iterrows():
                sequence = normalize_sequence(row.get('target_sequence', ''))
                if not sequence or sequence.lower() == 'nan':
                    continue
                target_metadata_map[sequence] = {
                    'UniprotId': '' if pd.isna(row.get('UniprotId')) else str(row.get('UniprotId')).strip(),
                    'geneName': '' if pd.isna(row.get('geneName')) else str(row.get('geneName')).strip(),
                    'protein_recommendedName': '' if pd.isna(row.get('protein_recommendedName')) else str(row.get('protein_recommendedName')).strip(),
                }
        else:
            # The optional metadata workbook is absent in some deployments;
            # derive the unique target sequences from BACPI's interaction table.
            if not os.path.exists(interaction_data_path):
                raise Exception(f'Target sequences file not found: {target_sequences_path}')
            with open(interaction_data_path, 'r', encoding='utf-8') as handle:
                for line in handle:
                    parts = line.strip().split()
                    if len(parts) < 2:
                        continue
                    sequence = normalize_sequence(parts[1])
                    if sequence:
                        target_metadata_map.setdefault(sequence, {
                            'UniprotId': '',
                            'geneName': '',
                            'protein_recommendedName': '',
                        })

        target_sequences = list(target_metadata_map.keys())

        if not target_sequences:
            raise Exception('No target sequences available for prediction')
        
        # 验证和预处理SMILES
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise Exception('Invalid SMILES string')
        
        mol = Chem.AddHs(mol)
        atoms = create_atoms(mol)
        i_jbond_dict = create_ijbonddict(mol)
        fingerprints = atom_features(atoms, i_jbond_dict, radius=2)
        adjacency = create_adjacency(mol)
        fp_string = get_fingerprints(mol)
        
        # 加载模型
        device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        model = torch.load(checkpoint_path, map_location=device, weights_only=False)
        model.to(device)
        model.eval()
        
        logger.info(f"Processing {len(target_sequences)} target sequences with BACPI...")
        
        results = []
        
        # 对每个靶点序列进行预测
        with torch.no_grad():
            for idx, target_sequence in enumerate(target_sequences):
                try:
                    raw_target_sequence = target_sequence
                    sequence = f'-{target_sequence}='
                    ngram = 3
                    words = []
                    skip_sequence = False
                    
                    for i in range(len(sequence) - ngram + 1):
                        token = sequence[i:i + ngram]
                        if token not in word_dict:
                            skip_sequence = True
                            break
                        words.append(word_dict[token])
                    
                    if skip_sequence:
                        continue
                    
                    compounds = np.array([fingerprints])
                    adjacencies = np.array([adjacency])
                    fps = np.array([fp_string])
                    proteins = np.array([np.array(words)])
                    interactions = np.array([[0]])
                    batch_data = [compounds, adjacencies, fps, proteins, interactions]
                    
                    atoms_pad, atoms_mask, adjacencies_pad, batch_fps, amino_pad, amino_mask, _ = batch2tensor(batch_data, device)
                    
                    pred = model(atoms_pad, atoms_mask, adjacencies_pad, amino_pad, amino_mask, batch_fps)
                    probs = torch.softmax(pred, dim=1).cpu().numpy()
                    
                    probability = float(probs[0][1])
                    
                    display_seq = target_sequence[:80] + '...' if len(target_sequence) > 80 else target_sequence
                    metadata = target_metadata_map.get(target_sequence, {})
                    results.append({
                        'target_sequence': display_seq,
                        'UniprotId': metadata.get('UniprotId', ''),
                        'geneName': metadata.get('geneName', ''),
                        'protein_recommendedName': metadata.get('protein_recommendedName', ''),
                        'predicted_score': round(probability, 4)
                    })
                
                except Exception as e:
                    logger.warning(f"Error processing sequence {idx}: {e}")
                    continue
        
        logger.info(f"Processed {len(results)} sequences successfully")
        
        if not results:
            raise Exception('No predictions generated')
        
        # 按predicted_score从大到小排列
        results.sort(key=lambda item: item['predicted_score'], reverse=True)
        top_results = results[:top_n]
        
        # 保存结果
        result_json = json.dumps({
            'success': True,
            'input_smiles': smiles,
            'top_n': top_n,
            'total_targets': len(results),
            'processed_sequences': len(target_sequences),
            'results': top_results
        })
        
        task.result_data = result_json
        task.status = 'completed'
        task.completed_at = timezone.now()
        task.save()
        
        logger.info(f"DTI prediction task completed: {task_id}")
    
    except Exception as e:
        import traceback
        error_msg = f"Error during DTI prediction: {str(e)}"
        logger.error(f"{error_msg}\n{traceback.format_exc()}")
        
        try:
            task = DTIPredictionTask.objects.get(task_id=task_id)
            task.status = 'failed'
            task.error_message = error_msg
            task.save()
        except:
            pass


@csrf_exempt
@require_http_methods(["POST"])
def dti_prediction_submit(request):
    """
    DTI预测任务提交API
    """
    try:
        data = json.loads(request.body)
        
        smiles = str(data.get('smiles', '')).strip()
        top_n = int(data.get('top_n', 10))
        
        # 验证输入
        if not smiles:
            return JsonResponse({
                'success': False,
                'message': 'SMILES is required'
            }, status=400)
        
        if top_n <= 0:
            return JsonResponse({
                'success': False,
                'message': 'Top target count must be a positive integer'
            }, status=400)
        
        # 创建任务ID
        task_id = str(uuid.uuid4())
        
        # 创建任务记录
        task = DTIPredictionTask.objects.create(
            task_id=task_id,
            smiles=smiles,
            top_n=top_n,
            status='pending'
        )
        
        # 启动后台任务线程
        task_thread = threading.Thread(
            target=process_dti_task,
            args=(task_id, smiles, top_n),
            daemon=True
        )
        task_thread.start()
        
        logger.info(f"DTI prediction task submitted: {task_id}")
        
        return JsonResponse({
            'success': True,
            'task_id': task_id,
            'message': 'Your prediction task has been submitted successfully.'
        })
    
    except Exception as e:
        logger.error(f"Error submitting DTI prediction task: {str(e)}")
        return JsonResponse({
            'success': False,
            'message': f'Error submitting task: {str(e)}'
        }, status=500)


@csrf_exempt
@require_http_methods(["GET"])
def check_dti_task_status(request, task_id):
    """
    检查DTI任务状态API
    """
    try:
        task = DTIPredictionTask.objects.get(task_id=task_id)
        
        response_data = {
            'task_id': task.task_id,
            'status': task.status,
            'created_at': task.created_at.isoformat(),
        }
        
        if task.status == 'completed' and task.result_data:
            response_data['result'] = json.loads(task.result_data)
        elif task.status == 'failed':
            response_data['error'] = task.error_message
        
        return JsonResponse(response_data)
    
    except DTIPredictionTask.DoesNotExist:
        return JsonResponse({
            'error': 'Task not found'
        }, status=404)
    except Exception as e:
        logger.error(f"Error checking DTI task status: {str(e)}")
        return JsonResponse({
            'error': str(e)
        }, status=500)


def dti_prediction_waiting(request, task_id):
    """
    DTI预测等待页面视图
    """
    context = {
        'task_id': task_id,
        'task_type': 'DTI',
        'check_url': f'/natactome/api/check-dti-task/{task_id}/',
        'result_url': f'/natactome/dti-prediction-result/{task_id}/'
    }
    return render(request, 'prediction_waiting.html', context)


def dti_prediction_result(request, task_id):
    """
    DTI预测结果页面视图
    """
    try:
        task = DTIPredictionTask.objects.get(task_id=task_id)
        
        if task.status == 'completed' and task.result_data:
            result = json.loads(task.result_data)
            context = {
                'task_id': task_id,
                'task_type': 'DTI',
                'status': 'completed',
                'result': result
            }
        elif task.status == 'failed':
            context = {
                'task_id': task_id,
                'task_type': 'DTI',
                'status': 'failed',
                'error': task.error_message
            }
        else:
            context = {
                'task_id': task_id,
                'task_type': 'DTI',
                'status': task.status
            }
        
        return render(request, 'prediction_result.html', context)
    
    except DTIPredictionTask.DoesNotExist:
        return render(request, 'prediction_result.html', {
            'task_id': task_id,
            'task_type': 'DTI',
            'status': 'not_found',
            'error': 'Task not found'
        })

