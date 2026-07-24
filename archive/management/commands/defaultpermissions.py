from django.contrib.contenttypes.models import ContentType
from django.contrib.auth.models import Permission, User

from django.core.management.base import BaseCommand


class Command(BaseCommand):
    help = 'Creates the custom archive permissions (can_view_images, can_analyze_images)'

    def createPermission(self, model, name, title):
        content_type = ContentType.objects.get_for_model(model)

        if Permission.objects.filter(codename=name, content_type=content_type).exists():
            self.stdout.write(f"Permission {name} already exists")
            return

        Permission.objects.create(
            codename=name,
            name=title,
            content_type=content_type,
        )
        self.stdout.write(f"Created permission {name}: {title}")

    def handle(self, *args, **kwargs):
        self.createPermission(User, 'can_view_images', 'Can view images')
        self.createPermission(User, 'can_analyze_images', 'Can analyze images')
