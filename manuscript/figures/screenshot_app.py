"""Local entry point used only to capture interface screenshots.

Identical to streamlit_app.py except that the Supabase client is made unavailable, so MUMO runs in
its documented local-only mode (no sign-in) instead of bouncing to the hosted login page. Nothing
else is changed: the chat, the router and every workflow are the shipped code.
"""
import os
import sys

sys.modules['supabase'] = None  # makes `from supabase import create_client` raise ImportError
ROOT = r'C:\Users\Mowris\.gemini\antigravity\scratch\mumo'
sys.path.insert(0, os.path.join(ROOT, 'src'))
from mumo_chat import *  # noqa: F401,F403,E402
