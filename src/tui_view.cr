require "tui"
require "./highlight"
require "./tui_parser"

lib LibC
  fun dup2(oldfd : Int32, newfd : Int32) : Int32
  fun isatty(fd : Int32) : Int32
end

class AlignmentTui < TUI::Widget
  @rows : Array(TuiData::Row)
  @filtered : Array(TuiData::Row)
  @annotations : Hash(String, TuiData::ReadAnnotation)
  @highlight_masks : Hash(String, Highlight::Mask)
  @use_color : Bool
  @selected : Int32 = 0
  @top : Int32 = 0
  @hscroll : Int32 = 0
  @query_text : String = ""
  @strand_filter : String? = nil
  @only_variant : Bool = false
  @min_mapq : Int32? = nil
  @show_detail : Bool = false
  @show_annotations : Bool = true
  @show_help : Bool = false
  @input_mode : Symbol? = nil
  @input_buffer : String = ""

  def initialize(data : TuiData::Data, annotations : Hash(String, TuiData::ReadAnnotation),
                 use_color : Bool,
                 highlight_masks : Hash(String, Highlight::Mask)? = nil)
    super(1, 1, 80, 24)
    @rows = data.rows
    @filtered = @rows.dup
    @annotations = annotations
    @highlight_masks = highlight_masks || {} of String => Highlight::Mask
    @use_color = use_color
  end

  def status_hint : String
    " /:ID  m:MAPQ  v:variants  s:strand  r:reset  ?:help | j/k:read h/l:scroll i:details q:quit"
  end

  def handle_key(ev : TUI::KeyEvent) : Bool
    if @show_help
      @show_help = false
      return true
    end
    if @input_mode
      return handle_input_key(ev)
    end

    case ev.key
    when TUI::Key::Up
      move_selection(-1)
    when TUI::Key::Down
      move_selection(1)
    when TUI::Key::PageUp
      move_selection(-Math.max(1, @height // 4))
    when TUI::Key::PageDown
      move_selection(Math.max(1, @height // 4))
    when TUI::Key::Home
      @selected = 0
      @top = 0
    when TUI::Key::End
      @selected = Math.max(0, @filtered.size - 1)
    when TUI::Key::Left
      @hscroll = Math.max(0, @hscroll - 10)
    when TUI::Key::Right
      @hscroll += 10
    when TUI::Key::MouseWheelUp
      move_selection(-3)
    when TUI::Key::MouseWheelDown
      move_selection(3)
    when TUI::Key::Esc
      reset_filters
    when TUI::Key::Char
      case ev.char
      when 'j' then move_selection(1)
      when 'k' then move_selection(-1)
      when 'g' then @selected = 0; @top = 0
      when 'G' then @selected = Math.max(0, @filtered.size - 1)
      when 'h' then @hscroll = Math.max(0, @hscroll - 10)
      when 'l' then @hscroll += 10
      when 'H' then @hscroll = Math.max(0, @hscroll - Math.max(10, @width // 2))
      when 'L' then @hscroll += Math.max(10, @width // 2)
      when 'v'
        @only_variant = !@only_variant
        apply_filter
      when 's'
        @strand_filter = case @strand_filter
                         when nil then "+"
                         when "+" then "-"
                         else          nil
                         end
        apply_filter
      when 'r' then reset_filters
      when '/'
        @input_mode = :search
        @input_buffer = ""
      when 'm'
        @input_mode = :mapq
        @input_buffer = ""
      when 'i' then @show_detail = !@show_detail
      when 'a' then @show_annotations = !@show_annotations
      when 'c' then @use_color = !@use_color
      when '?' then @show_help = true
      when 'q' then return false
      else
        return false
      end
    else
      return false
    end
    true
  end

  def render : Nil
    h = @height
    w = @width
    if h < 9 || w < 25
      @buffer.set(0, 0, TUI::Term.fit("Terminal too small for bam2msa TUI", w))
      return
    end
    if @show_help
      render_help(h, w)
      return
    end

    row = current_row
    id_width = 12
    unless @rows.empty?
      id_width = Math.min(24, Math.max(8, @rows.max_of { |r| r.query_id.size }))
    end
    prefix_width = id_width + 2
    seq_width = Math.max(1, w - prefix_width)

    region = row ? row.region : (@rows.first?.try(&.region) || "-")
    shown = @filtered.size
    selected_label = shown > 0 ? "#{@selected + 1}/#{shown}" : "0/0"
    header = " bam2msa TUI | #{region} | reads #{selected_label} (total #{@rows.size}) | cols #{@hscroll + 1}-#{@hscroll + seq_width} | #{status_text}"
    put(0, 0, header, TUI::Style.new(bold: true))
    put(1, 0, legend_text, TUI::Style.new(dim: true))

    if row
      ruler = TuiData.build_ruler(row, @hscroll, seq_width)
      put(2, prefix_width, ruler, TUI::Style.new(dim: true))
      put(3, 0, "  #{pad_text("REF", id_width)}")
      draw_sequence(3, prefix_width, row.ref_msa, row, ref: true)
    end

    list_start = 4
    detail_height = @show_detail ? 7 : 2
    list_end = Math.max(5, h - detail_height)
    list_rows = Math.max(1, list_end - list_start)

    if @rows.empty?
      put(list_start, 0, " No aligned reads in input")
    elsif @filtered.empty?
      put(list_start, 0, " No reads match the current filter (press r to reset)")
    else
      if @selected < @top
        @top = @selected
      end
      if @selected >= @top + list_rows
        @top = @selected - list_rows + 1
      end
      @top = Math.max(0, Math.min(@top, Math.max(0, @filtered.size - list_rows)))
      screen_index = 0
      while screen_index < list_rows
        index = @top + screen_index
        break if index >= @filtered.size
        item = @filtered[index]
        selected = index == @selected
        marker = selected ? ">" : " "
        label = "#{marker} #{pad_text(item.query_id, id_width - 1)}"
        style = selected ? TUI::Style.new(bold: true, reverse: true) : TUI::Style.new
        put(list_start + screen_index, 0, label, style)
        draw_sequence(list_start + screen_index, prefix_width, item.query_msa, item, ref: false)
        screen_index += 1
      end
    end

    if row && @show_detail
      lines = detail_lines(row, Math.max(1, h - list_end - 1))
      lines.each_with_index do |line, offset|
        put(list_end + offset, 0, line)
      end
    end

    if @input_mode
      label = @input_mode == :search ? "Search read ID (Enter apply, Esc cancel): " : "Minimum MAPQ (Enter apply, Esc cancel): "
      put(h - 1, 0, label + @input_buffer + "_", TUI::Style.new(reverse: true))
    end
  end

  private def legend_text : String
    if @use_color
      text = "Legend: X=red mismatch D=blue del I=magenta ins REF=green"
      text += " Ybg=ref-highlight" unless @highlight_masks.empty?
      text
    else
      "Legend: colors off (c to enable) | X=mismatch D=deletion I=insertion REF=reference"
    end
  end

  private def handle_input_key(ev : TUI::KeyEvent) : Bool
    case ev.key
    when TUI::Key::Enter
      if @input_mode == :search
        @query_text = @input_buffer.strip
      elsif @input_mode == :mapq
        value = @input_buffer.strip
        @min_mapq = value.empty? ? nil : value.to_i?
      end
      @input_mode = nil
      @input_buffer = ""
      apply_filter
    when TUI::Key::Esc
      @input_mode = nil
      @input_buffer = ""
    when TUI::Key::Backspace
      @input_buffer = @input_buffer[0...-1] unless @input_buffer.empty?
    when TUI::Key::Char
      @input_buffer += ev.char
    end
    true
  end

  private def move_selection(delta : Int32) : Nil
    @selected = Math.max(0, Math.min(@selected + delta, Math.max(0, @filtered.size - 1)))
  end

  private def reset_filters : Nil
    @query_text = ""
    @strand_filter = nil
    @only_variant = false
    @min_mapq = nil
    apply_filter
  end

  private def apply_filter : Nil
    @filtered = TuiData.filter_rows(@rows, @query_text, @strand_filter, @only_variant, @min_mapq)
    @selected = 0
    @top = 0
  end

  private def current_row : TuiData::Row?
    return nil if @filtered.empty?
    @selected = Math.max(0, Math.min(@selected, @filtered.size - 1))
    @filtered[@selected]
  end

  private def status_text : String
    parts = [] of String
    parts << "id~#{@query_text}" unless @query_text.empty?
    parts << "strand=#{@strand_filter}" if @strand_filter
    parts << "variants-only" if @only_variant
    parts << "mapq>=#{@min_mapq}" if @min_mapq
    "filter: #{parts.empty? ? "all" : parts.join(", ")}"
  end

  private def pad_text(text : String, width : Int32) : String
    return text if width <= 0
    return text[0...width] if text.size > width
    text + " " * (width - text.size)
  end

  private def put(row : Int32, col : Int32, text : String, style : TUI::Style = TUI::Style.new) : Nil
    return if row < 0 || row >= @height || col < 0 || col >= @width
    max_width = @width - col
    return if max_width <= 0
    fitted = TUI::Term.fit(text, max_width)
    @buffer.set(row, col, TUI::Term.apply(style, fitted))
  end

  private def style_for(marker : Char) : TUI::Style
    return TUI::Style.new unless @use_color
    case marker
    when 'X' then TUI::Style.new(fg: TUI.color(:white), bg: TUI.color(:red))
    when 'D' then TUI::Style.new(fg: TUI.color(:white), bg: TUI.color(:blue))
    when 'I' then TUI::Style.new(fg: TUI.color(:white), bg: TUI.color(:magenta))
    when '=' then TUI::Style.new
    else          TUI::Style.new(fg: TUI.color(:yellow))
    end
  end

  private def draw_sequence(row : Int32, col : Int32, sequence : String,
                            item : TuiData::Row?, ref : Bool) : Nil
    return if row < 0 || row >= @height || col < 0 || col >= @width
    max_cols = @width - col
    start = @hscroll
    finish = Math.min(sequence.size, start + max_cols)
    return if start >= finish
    if ref
      if !@use_color || item.nil? || !@highlight_masks.has_key?(item.region)
        style = @use_color ? TUI::Style.new(fg: TUI.color(:green)) : TUI::Style.new
        @buffer.set(row, col, TUI::Term.apply(style, sequence[start...finish]))
        return
      end
      mask = @highlight_masks[item.region]
      coordinates = TuiData.reference_coordinates(item)
      index = start
      highlight_style = TUI::Style.new(fg: TUI.color(0), bg: TUI.color(:yellow))
      reference_style = TUI::Style.new(fg: TUI.color(:green))
      while index < finish
        coordinate = index < coordinates.size ? coordinates[index] : nil
        style = coordinate && mask.covers?(coordinate) ? highlight_style : reference_style
        @buffer.set(row, col + index - start, TUI::Term.apply(style, sequence[index].to_s))
        index += 1
      end
      return
    end
    if item.nil? || !@use_color
      @buffer.set(row, col, sequence[start...finish])
      return
    end
    index = start
    while index < finish
      char = sequence[index]
      marker = index < item.consensus.size ? item.consensus[index] : '='
      style = style_for(marker)
      @buffer.set(row, col + index - start, TUI::Term.apply(style, char.to_s))
      index += 1
    end
  end

  private def annotation_text(row : TuiData::Row, limit : Int32) : Array(String)
    note = @annotations[row.query_id]?
    return [] of String if note.nil? || !@show_annotations
    lines = note.summaries.map { |item| "  annotation: #{item}" }
    if lines.empty?
      lines = note.variants.map { |item| "  variant: #{item}" }
    end
    if limit > 0 && lines.size > limit
      total = note.summaries.size + note.variants.size
      lines = lines[0, limit]
      lines << "  ... (#{total} annotation rows total)"
    end
    lines
  end

  private def detail_lines(row : TuiData::Row, limit : Int32) : Array(String)
    lines = [
      "  read=#{row.query_id} type=#{row.r1_or_r2} strand=#{row.strand} flag=#{row.flag} pos=#{row.pos} mapq=#{row.mapq} cigar=#{row.cigar}",
      "  ref=#{row.ref_align_start}-#{row.ref_align_end} softclip=#{row.softclip_left}/#{row.softclip_right} read_align=#{row.read_align_start}-#{row.read_align_end} len=#{row.read_length}",
    ]
    lines.concat(annotation_text(row, Math.max(0, limit - lines.size)))
    lines[0, Math.min(limit, lines.size)]
  end

  private def render_help(h : Int32, w : Int32) : Nil
    lines = [
      "bam2msa TUI key help",
      "",
      "Colors (when enabled; c toggles):",
      "  X = mismatch (red background)",
      "  D = deletion (blue background)",
      "  I = insertion (magenta background)",
      "  REF = reference row (green foreground)",
      "  Ybg = ref highlight (yellow background)",
      "  ~ / s / other = boundary/softclip (yellow foreground)",
      "",
      "Filters:",
      "  /  read ID substring (Enter apply, Esc cancel, Backspace delete)",
      "  m  minimum MAPQ (empty resets; Enter apply, Esc cancel)",
      "  v  only reads with SNP/insertion/deletion",
      "  s  cycle strand: all / + / -",
      "  r  reset all filters",
      "  active filter is shown in the header",
      "",
      "Navigation:",
      "  q quit | j/k or Up/Down read | g/G first/last | PgUp/PgDn page",
      "  h/l or Left/Right scroll | H/L large scroll | i details | a annotation",
      "  c color | ? help",
      "",
      "Press any key to return",
    ]
    lines.each_with_index do |line, index|
      break if index >= h
      put(index, 0, line, index == 0 ? TUI::Style.new(bold: true) : TUI::Style.new)
    end
  end

end


module TuiView
  def self.ensure_interactive : Nil
    if LibC.isatty(1) == 0
      raise "error: TUI requires interactive stdout (do not redirect screen output)"
    end
  end

  def self.open_tty_input : File?
    return nil if LibC.isatty(0) != 0
    begin
      handle = File.open("/dev/tty", "r+")
    rescue ex
      raise "error: cannot open controlling terminal for TUI input: #{ex.message}"
    end
    if LibC.dup2(handle.fd, 0) != 0
      handle.close
      raise "error: cannot attach controlling terminal to stdin"
    end
    handle
  end

  def self.run(data : TuiData::Data, annotations : Hash(String, TuiData::ReadAnnotation),
               use_color : Bool = true,
               highlight_masks : Hash(String, Highlight::Mask)? = nil) : Nil
    ensure_interactive
    tty_handle = open_tty_input
    screen = TUI::Screen.new
    view = AlignmentTui.new(data, annotations, use_color, highlight_masks)
    nav = TUI::NavStack(TUI::Widget).new(view.as(TUI::Widget))
    runtime = TUI::Runtime.new(screen, nav, ->(ev : TUI::KeyEvent) {
      consumed = view.handle_key(ev)
      unless consumed
        if ev.key == TUI::Key::Char && ev.char == 'q'
          exit
        end
      end
      nil
    })
    runtime.run
    tty_handle.try(&.close)
  end
end
