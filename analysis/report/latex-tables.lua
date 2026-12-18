-- latex-tables.lua: keep LaTeX tables in a Word render.
--
-- Pandoc writes raw LaTeX only to LaTeX output, so a Word render
-- drops every ```{=latex} table and every inline \ref{tab:...}.
-- This filter parses each raw LaTeX block as LaTeX, numbers the
-- tables in order of their \label, puts 'Table N.' before each
-- caption, and replaces \ref{tab:...} with the number.
--
-- Pandoc's LaTeX reader does not know tabularx, \makecell or
-- \cmidrule, so these are simplified before parsing: tabularx
-- becomes a tabular of left-aligned columns, a makecell's lines are
-- joined, and cmidrules are removed. A block that does not parse is
-- kept as is, which Word drops.
--
-- Use: rmarkdown::render(..., output_format =
--   bookdown::word_document2(pandoc_args = c('--lua-filter',
--   'path/to/latex-tables.lua')))

local preamble = '\\newcommand{\\setstretch}[1]{}\n'

local function group(s, i)
  local depth = 0
  for j = i, #s do
    local c = s:sub(j, j)
    if c == '{' then
      depth = depth + 1
    elseif c == '}' then
      depth = depth - 1
      if depth == 0 then
        return s:sub(i + 1, j - 1), j + 1
      end
    end
  end
  return nil, nil
end

local function ncols(spec)
  spec = spec:gsub('[>@<!]%b{}', '')
  local n = 0
  for _ in spec:gmatch('[lrcXYpmb]') do
    n = n + 1
  end
  return n
end

local function untabularx(s)
  local out, pos = {}, 1
  while true do
    local a, b = s:find('\\begin{tabularx}', pos, true)
    if not a then
      break
    end
    local _, after_width = group(s, b + 1)
    local spec, after_spec = group(s, after_width or b + 1)
    if not spec then
      break
    end
    out[#out + 1] = s:sub(pos, a - 1)
    out[#out + 1] = '\\begin{tabular}{' ..
      string.rep('l', ncols(spec)) .. '}'
    pos = after_spec
  end
  out[#out + 1] = s:sub(pos)
  return (table.concat(out):gsub('\\end{tabularx}', '\\end{tabular}'))
end

local function simplify(s)
  s = s:gsub('\\makecell%b[](%b{})', '\\makecell%1')
  s = s:gsub('\\makecell(%b{})', function(g)
    return (g:sub(2, -2):gsub('\\\\', ' '))
  end)
  s = s:gsub('\\cmidrule%b()%b{}', '')
  s = s:gsub('\\cmidrule%b{}', '')
  return s
end

local function is_latex(el)
  return el.format == 'latex' or el.format == 'tex'
end

function Pandoc(doc)
  local numbers, count = {}, 0

  local function number_caption(tbl)
    local id = tbl.identifier
    if id == '' then
      return
    end
    local first = numbers[id] == nil
    if first then
      count = count + 1
      numbers[id] = count
    end
    local caption = tbl.caption.long
    if not first then
      -- A second tabular under one \label repeats the caption.
      tbl.caption.long = pandoc.Blocks({})
      return
    end
    if #caption > 0 and caption[1].t == 'Plain' then
      caption[1].content:insert(1, pandoc.Space())
      caption[1].content:insert(1,
        pandoc.Strong('Table ' .. numbers[id] .. '.'))
    end
  end

  doc = doc:walk({
    RawBlock = function(el)
      if not is_latex(el) then
        return nil
      end
      local text = preamble .. simplify(untabularx(el.text))
      local ok, parsed = pcall(pandoc.read, text, 'latex')
      if not ok or #parsed.blocks == 0 then
        return nil
      end
      local blocks = pandoc.Blocks(parsed.blocks):walk({
        Table = function(tbl)
          number_caption(tbl)
          return tbl
        end,
      })
      return blocks
    end,
  })

  return doc:walk({
    Link = function(el)
      local key = el.attributes['reference']
      if el.attributes['reference-type'] and key and numbers[key] then
        return pandoc.Str(tostring(numbers[key]))
      end
      return nil
    end,
    RawInline = function(el)
      if not is_latex(el) then
        return nil
      end
      local key = el.text:match('^\\ref{(.-)}$')
      if key and numbers[key] then
        return pandoc.Str(tostring(numbers[key]))
      end
      return nil
    end,
  })
end
