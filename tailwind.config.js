/** @type {import('tailwindcss').Config} */
export default {
  content: ['./index.html', './src/**/*.{ts,tsx}'],
  // Scoped, not global: dark: variants only take effect inside an ancestor
  // carrying the "dark" class, which only the Map page's plot panel ever
  // applies (a local per-viewer toggle, not a site-wide theme).
  darkMode: 'class',
  theme: {
    extend: {
      colors: {
        // SoybeanQTLdb: "wheat" is the framework's neutral scale (every surface, border and text colour); here a
        // cool slate. Tailwind's green is remapped to one soft soybean-leaf green, the only accent colour.
        wheat: {
          50:  '#ffffff',
          100: '#f5f7f9',
          200: '#e4e9ee',
          300: '#cfd7df',
          400: '#9aa7b4',
          500: '#6b7886',
          600: '#4b5765',
          700: '#36414d',
          800: '#232c36',
          900: '#141a21',
        },
        green: {
          50:  '#effaf3',
          100: '#d8f3e2',
          200: '#b1e6c6',
          300: '#7fd3a4',
          400: '#4bb97f',
          500: '#2a9d63',
          600: '#1d804f',
          700: '#196642',
          800: '#175237',
          900: '#13432e',
          950: '#082519',
        },
        ink: {
          700: '#2c3a34',
          800: '#1a2420',
          900: '#0f1613',
        },
      },
      fontFamily: {
        sans: ['"Plus Jakarta Sans"', 'ui-sans-serif', 'system-ui', 'sans-serif'],
        // Headings use the same family (the framework calls the heading face "serif").
        serif: ['"Plus Jakarta Sans"', 'ui-sans-serif', 'system-ui', 'sans-serif'],
        mono: ['ui-monospace', 'SFMono-Regular', 'Menlo', 'monospace'],
      },
    },
  },
  plugins: [],
}
