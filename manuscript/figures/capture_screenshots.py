"""Capture interface screenshots of the live MUMO service for Figures 3 and 4.

Fixed window size and device scale, so the figures are reproducible. Writes PNGs to
manuscript/figures/screens/ and prints what it found, so a failed step is visible rather than silent.
"""
import os
import sys
from pathlib import Path

os.environ.setdefault('PLAYWRIGHT_BROWSERS_PATH', r'E:\playwright-browsers')
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
from playwright.sync_api import sync_playwright  # noqa: E402

URL = sys.argv[1] if len(sys.argv) > 1 else 'https://mowriss-mumo.hf.space'
OUT = Path(__file__).parent / 'screens'
OUT.mkdir(exist_ok=True)
W, H, SCALE = 1440, 900, 2


def shot(page, name, full=False):
    path = OUT / f'{name}.png'
    page.screenshot(path=str(path), full_page=full)
    print(f'  saved {path.name} ({path.stat().st_size // 1024} KB)', flush=True)
    return path


with sync_playwright() as p:
    browser = p.chromium.launch()
    ctx = browser.new_context(viewport={'width': W, 'height': H}, device_scale_factor=SCALE)
    page = ctx.new_page()
    print('opening', URL, flush=True)
    page.goto(URL, wait_until='domcontentloaded', timeout=120_000)
    # Streamlit renders after its websocket connects; wait for real content, not a fixed sleep
    for attempt in range(30):
        page.wait_for_timeout(2000)
        text = page.inner_text('body')
        if len(text.strip()) > 200:
            break
    print(f'page text after load: {len(text)} characters', flush=True)
    print('---- first 600 characters ----', flush=True)
    print(text[:600], flush=True)
    print('-----------------------------', flush=True)
    shot(page, 'A_landing')
    shot(page, 'A_landing_full', full=True)

    # what can be interacted with
    for sel, label in [('textarea', 'textarea'), ('input[type=text]', 'text input'),
                       ('button', 'button'), ('[data-testid="stChatInput"]', 'chat input')]:
        els = page.query_selector_all(sel)
        print(f'{label}: {len(els)}', flush=True)
        for e in els[:8]:
            t = (e.inner_text() or e.get_attribute('placeholder') or '').strip().replace('\n', ' ')
            if t:
                print(f'   - {t[:70]}', flush=True)
    ctx.close()
    browser.close()
print('done')
