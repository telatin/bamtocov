# Standalone HTML Page — Design Guidelines

Create an HTML page that visually matches the bamtocov documentation site without being part of the Jekyll build.

---

## 1. Required Assets

- **Font:** [Inter](https://fonts.google.com/specimen/Inter) (weights 400, 500, 600, 700)
- **Font import:** `<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap" rel="stylesheet">`
- **Mono font stack:** `'SF Mono', 'Fira Code', 'Fira Mono', 'Roboto Mono', monospace`

## 2. Color System (CSS Custom Properties)

Define on `:root` (light) and `[data-theme="dark"]` (dark). Switch theme by toggling `data-theme` on `<html>`.

| Variable | Light | Dark |
|---|---|---|
| `--bg-color` | `#ffffff` | `#1a1a2e` |
| `--bg-secondary` | `#F5F4F7` | `#16162a` |
| `--text-color` | `#160F26` | `#e2e2e8` |
| `--text-secondary` | `#6E6380` | `#a0a0b0` |
| `--text-muted` | `#9F97AD` | `#6c6c80` |
| `--border-color` | `#E8E6ED` | `#2a2a40` |
| `--link-color` | `#4256E7` | `#8B99F0` |
| `--link-hover` | `#4256E7` | `#a0aef5` |
| `--code-bg` | `#F5F4F7` | `#2a2a40` |
| `--code-block-bg` | `#1e1e2e` | `#11111b` |
| `--fusion-accent` | `#f98816` | `#f98816` |

**Additional named colors** (not variables, use directly):
- Brand orange: `#f98816`
- Link blue: `#4256E7`
- Link blue dark: `#01166b`

## 3. Page Skeleton

```html
<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <link rel="preconnect" href="https://fonts.googleapis.com">
  <link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap" rel="stylesheet">
  <link rel="stylesheet" href="styles.css">
  <script>
    // Prevent flash of wrong theme
    (function() {
      var theme = localStorage.getItem('theme');
      if (theme === 'dark' || (!theme && window.matchMedia('(prefers-color-scheme: dark)').matches)) {
        document.documentElement.setAttribute('data-theme', 'dark');
      }
    })();
  </script>
</head>
<body>
  <!-- header -->
  <!-- content -->
  <!-- footer -->
  <script src="dark-mode.js"></script>
</body>
</html>
```

## 4. Typography

| Element | Font Size | Weight | Other |
|---|---|---|---|
| Body | `0.9375rem` (15px) | 400 | `line-height: 1.7`, color: `var(--text-color)` |
| `h1` | `1.875rem` (30px) | 700 | `letter-spacing: -0.02em`, `line-height: 1.3` |
| `h2` | `1.5rem` (24px) | 600 | `line-height: 1.35`, bottom border `1px solid var(--border-color)` |
| `h3` | `1.25rem` (20px) | 600 | `line-height: 1.4` |
| `h4` | `1.125rem` (18px) | 600 | |
| Small | `0.8125rem` (13px) | — | Used for sidebar, breadcrumbs |
| X-small | `0.75rem` (12px) | — | Used for TOC, footer copyright, pagination labels |

**Headings spacing:** `h2` → margin-top `2rem`, margin-bottom `1rem`; `h3`/`h4` → margin-top `1.5rem`.

## 5. Layout Components

### Header (`height: 4rem`, sticky)
```
.site-header — position: sticky; top: 0; z-index: 100; backdrop-filter: blur(8px)
  .header-inner — flex, space-between, height: 100%, padding: 0 1.5rem
    .header-logo — flex, align-items: center, gap: 0.75rem
      img.logo-img — height: 28px
      span.logo-text — font-size: 0.8125rem, color: var(--text-secondary)
                        border-left: 1px solid var(--border-color)
    .header-actions — flex, gap: 1rem
      .dark-mode-toggle — 36x36px, border, rounded, cursor pointer
```

### Footer
```
.site-footer — border-top, bg: var(--bg-secondary), padding: 2rem 1.5rem
  .footer-inner — max-width: 780px, margin: 0 auto
    .footer-links — flex wrap, gap: 1rem
    .footer-bottom — flex space-between wrap
      .footer-copyright — font-size: 0.75rem, color: var(--text-muted)
      .footer-legal — flex gap: 1rem
```

### Content Area
```
article.markdown-body — max-width: 780px, margin: 0 auto, padding: 2rem
```

## 6. Component Styles

### Links
- Color: `var(--link-color)`, hover: `var(--link-hover)`, hover underline

### Inline Code
- Font: mono stack, `0.85em`, padding `0.15em 0.4em`, bg: `var(--code-bg)`, rounded 4px

### Code Blocks (`<pre>`)
- Font size: `0.8125rem`, bg: `var(--code-block-bg)`, text: `#cdd6f4`
- Padding: `1rem`, rounded 6px, overflow-x: auto, line-height: 1.5

### Tables
- Full width, collapsed borders, cells: `padding: 0.75rem 1rem`, border `1px solid var(--border-color)`
- `<th>`: weight 600, bg `var(--bg-secondary)`
- Zebra striping: `tr:nth-child(even)` → bg `var(--bg-secondary)`

### Blockquotes
- Left border `3px solid var(--border-color)`, bg `var(--bg-secondary)`, rounded right corners 4px

### Horizontal Rules
- `border: none`, `border-top: 1px solid var(--border-color)`, margin `2rem 0`

### Admonitions
```
.admonition — margin: 1rem 0, border-radius: 6px, border-left: 4px solid
  .admonition-heading — flex, gap: 0.5rem, padding: 0.75rem 1rem, font-weight: 600, font-size: 0.8125rem
  .admonition-content — padding: 0 1rem 0.75rem, font-size: 0.8125rem

.admonition-note, .admonition-info  → border: #4285F4, bg: #E8F0FE, heading: #3572D8
.admonition-tip                     → border: #34A853, bg: #E6F4EA, heading: #2D9249
.admonition-caution                 → border: #F9AB00, bg: #FEF7E0, heading: #D48C00
.admonition-warning                 → border: #EA4335, bg: #FCE8E6, heading: #DE2E1F
```

### Pagination (prev/next links)
```
.pagination — flex space-between, border-top, margin-top: 2rem, padding-top: 1.5rem
.pagination-link — flex column, border, rounded 6px, padding: 0.75rem 1rem, max-width: 48%
                   hover → border-color: var(--fusion-accent)
.pagination-label — font-size: 0.75rem, uppercase, letter-spacing: 0.05em, color: var(--text-muted)
.pagination-title — font-size: 0.8125rem, weight 500, color: var(--link-color)
```

### Breadcrumbs
```
.breadcrumb-list — flex, font-size: 0.75rem, color: var(--text-muted)
.breadcrumb-item:not(:last-child)::after → content: '/', margin: 0 0.5rem
```

## 7. Dark Mode Toggle Script

```javascript
// dark-mode.js
(function() {
  const toggle = document.querySelector('.dark-mode-toggle');
  if (!toggle) return;
  toggle.addEventListener('click', function() {
    const html = document.documentElement;
    const theme = html.getAttribute('data-theme') === 'dark' ? 'light' : 'dark';
    html.setAttribute('data-theme', theme);
    localStorage.setItem('theme', theme);
  });
})();
```

The button should contain two SVG icons (`.icon-sun` visible in light mode, `.icon-moon` visible in dark mode).

## 8. Spacing Scale

| Class | Value |
|---|---|
| `--space-1` | 0.25rem |
| `--space-2` | 0.5rem |
| `--space-3` | 0.75rem |
| `--space-4` | 1rem |
| `--space-5` | 1.25rem |
| `--space-6` | 1.5rem |
| `--space-8` | 2rem |

## 9. Border Radii

- Small: `4px` (inline code, nav links)
- Medium: `6px` (code blocks, admonitions, pagination, toggle button)
- Large: `8px`

## 10. Transitions

- Fast: `150ms ease` (links, nav items, toggle)
- Base: `200ms ease` (caret rotation)
- Slow: `300ms ease` (sidebar slide)

## 11. Minimal Font Size & Weight Reference

```
Brand heading / title:  0.8125rem / 500  (header logo text)
Sidebar links:          0.8125rem
TOC links:              0.75rem
Breadcrumbs:            0.75rem
Code blocks:            0.8125rem
Admonition text:        0.8125rem
Footer copyright:       0.75rem
Pagination label:       0.75rem uppercase
Button weight:          600  (sidebar category buttons)
```