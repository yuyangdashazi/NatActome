from django.http import HttpResponse
from django.utils.deprecation import MiddlewareMixin

class CORSMiddleware(MiddlewareMixin):
    """
    Simple CORS middleware to handle cross-origin requests
    """
    def process_response(self, request, response):
        # Add CORS headers to all responses
        response['Access-Control-Allow-Origin'] = '*'
        response['Access-Control-Allow-Methods'] = 'GET, POST, PUT, DELETE, OPTIONS'
        response['Access-Control-Allow-Headers'] = 'Content-Type, Authorization, X-Requested-With'
        response['Access-Control-Max-Age'] = '86400'
        
        # Handle preflight OPTIONS requests
        if request.method == 'OPTIONS':
            return HttpResponse(status=200)
        
        return response

