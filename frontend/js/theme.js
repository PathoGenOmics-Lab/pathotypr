// ============================================================================
// Theme Module
// ============================================================================

import { refreshChartsForTheme } from './visualization.js';

const SCHEME_LIGHT_SRC = 'pathotypr_scheme.webp';
const SCHEME_DARK_SRC = 'pathotypr_scheme-dark.webp';
// Half of the logo is drawn in the ink colour, which disappears on the dark
// sidebar. Same drawing, the two inks the theme uses.
const LOGO_LIGHT_SRC = 'logo.svg';
const LOGO_DARK_SRC = 'logo-dark.svg';

/**
 * Setup theme toggle button
 */
export function setupThemeToggle() {
  const themeToggle = document.getElementById('theme-toggle');
  if (themeToggle) {
    themeToggle.addEventListener('click', toggleTheme);
  }
}

/**
 * Toggle between light and dark theme
 */
export function toggleTheme() {
  const html = document.documentElement;
  const currentTheme = html.getAttribute('data-theme');
  const newTheme = currentTheme === 'dark' ? 'light' : 'dark';
  html.setAttribute('data-theme', newTheme);
  updateThemeUI(newTheme);
  localStorage.setItem('pathotypr-theme', newTheme);

  // Refresh charts to update label colors for new theme
  setTimeout(() => {
    refreshChartsForTheme();
  }, 50);
}

/**
 * Update theme UI elements
 */
function updateThemeUI(theme) {
  const themeLabel = document.querySelector('.theme-label');
  if (themeLabel) {
    themeLabel.innerHTML = theme === 'dark' ? 'DARK<br>MODE' : 'LIGHT<br>MODE';
  }
  const themeToggle = document.getElementById('theme-toggle');
  if (themeToggle) {
    themeToggle.setAttribute('aria-checked', theme === 'dark' ? 'true' : 'false');
  }

  updateSchemeImageForTheme(theme);
  updateLogoForTheme(theme);
}

function updateLogoForTheme(theme) {
  const src = theme === 'dark' ? LOGO_DARK_SRC : LOGO_LIGHT_SRC;
  document.querySelectorAll('#app-logo, #home-logo').forEach(img => {
    img.setAttribute('src', src);
  });
}

function updateSchemeImageForTheme(theme) {
  const schemeSrc = theme === 'dark' ? SCHEME_DARK_SRC : SCHEME_LIGHT_SRC;

  const schemeImg = document.getElementById('scheme-img');
  if (schemeImg) {
    schemeImg.setAttribute('src', schemeSrc);
  }

  const lightboxImg = document.querySelector('.scheme-lightbox-img');
  if (lightboxImg) {
    lightboxImg.setAttribute('src', schemeSrc);
  }
}

/**
 * Load saved theme from localStorage
 */
export function loadSavedTheme() {
  const savedTheme = localStorage.getItem('pathotypr-theme') || 'light';
  document.documentElement.setAttribute('data-theme', savedTheme);
  updateThemeUI(savedTheme);
}
