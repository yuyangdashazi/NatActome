# Generated manually for DTA and DTI prediction tasks

from django.db import migrations, models


class Migration(migrations.Migration):

    dependencies = [
        ('NPBioAct', '0001_initial'),
    ]

    operations = [
        migrations.CreateModel(
            name='DTAPredictionTask',
            fields=[
                ('task_id', models.CharField(max_length=100, primary_key=True, serialize=False, verbose_name='Task ID')),
                ('smiles', models.TextField(verbose_name='SMILES')),
                ('dataset_name', models.CharField(max_length=50, verbose_name='Dataset Name')),
                ('conditional_affinity', models.FloatField(default=6.0, verbose_name='Conditional Affinity')),
                ('top_n', models.IntegerField(verbose_name='Top N')),
                ('status', models.CharField(choices=[('pending', 'Pending'), ('processing', 'Processing'), ('completed', 'Completed'), ('failed', 'Failed')], default='pending', max_length=20, verbose_name='Status')),
                ('result_data', models.TextField(blank=True, null=True, verbose_name='Result Data')),
                ('error_message', models.TextField(blank=True, null=True, verbose_name='Error Message')),
                ('created_at', models.DateTimeField(auto_now_add=True, verbose_name='Created At')),
                ('updated_at', models.DateTimeField(auto_now=True, verbose_name='Updated At')),
                ('completed_at', models.DateTimeField(blank=True, null=True, verbose_name='Completed At')),
            ],
            options={
                'verbose_name': 'DTA Prediction Task',
                'verbose_name_plural': 'DTA Prediction Tasks',
                'db_table': 'dta_prediction_task',
                'ordering': ['-created_at'],
            },
        ),
        migrations.CreateModel(
            name='DTIPredictionTask',
            fields=[
                ('task_id', models.CharField(max_length=100, primary_key=True, serialize=False, verbose_name='Task ID')),
                ('smiles', models.TextField(verbose_name='SMILES')),
                ('top_n', models.IntegerField(verbose_name='Top N')),
                ('status', models.CharField(choices=[('pending', 'Pending'), ('processing', 'Processing'), ('completed', 'Completed'), ('failed', 'Failed')], default='pending', max_length=20, verbose_name='Status')),
                ('result_data', models.TextField(blank=True, null=True, verbose_name='Result Data')),
                ('error_message', models.TextField(blank=True, null=True, verbose_name='Error Message')),
                ('created_at', models.DateTimeField(auto_now_add=True, verbose_name='Created At')),
                ('updated_at', models.DateTimeField(auto_now=True, verbose_name='Updated At')),
                ('completed_at', models.DateTimeField(blank=True, null=True, verbose_name='Completed At')),
            ],
            options={
                'verbose_name': 'DTI Prediction Task',
                'verbose_name_plural': 'DTI Prediction Tasks',
                'db_table': 'dti_prediction_task',
                'ordering': ['-created_at'],
            },
        ),
    ]
