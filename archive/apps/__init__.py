from django.apps import AppConfig


class ArchiveConfig(AppConfig):
    """Main archive app; models live in archive/models.py."""
    default_auto_field = 'django.db.models.BigAutoField'
    name = 'archive'


class Favor2Config(AppConfig):
    """
    Virtual AppConfig registering the 'favor2' label.

    The observational models in archive/models.py use app_label='favor2' to
    keep them cleanly separated from Django's own tables and routed to the
    PostgreSQL 'favor2' database. Once django.contrib.contenttypes is enabled,
    Django requires an installed app with that label, otherwise it raises
    "No installed app with label 'favor2'". This minimal config provides that
    label without loading a second models module (the models are already
    imported via ArchiveConfig).
    """
    default_auto_field = 'django.db.models.BigAutoField'
    name = 'archive.apps.favor2_virtual'
    label = 'favor2'
    verbose_name = 'Favor2 Database Models'

    def ready(self):
        # Models are already loaded via ArchiveConfig; nothing to import here.
        pass
