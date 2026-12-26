require 'fileutils'

# doxygen >= 1.13 writes CSS relative colors, e.g.
#   hsl(from var(--note-color-bg) h s calc(l + var(--fragment-highlight-filter)))
#   hsl(from #f8d1cc h s calc(l + -3))
# which the libsass compiler used by doxysphinx cannot parse ("Function hsl is
# missing argument $saturation"), so `make doxysphinx` aborts. Replace them by
# the base color (only the hover highlight of admonition fragments is lost).
['./doxygen/html/doxygen.css', './doxygen2/html/doxygen.css'].each do |css|
  next unless File.exist?(css)
  txt = File.read(css)
  # with HTML_COLORSTYLE = LIGHT the colors are literals: hsl(from #f8d1cc h s calc(l + -3))
  fix = txt.gsub(/hsl\(from (var\(--[\w-]+\)|#\h+) h s calc\(l \+ (?:var\(--[\w-]+\)|-?[\d.]+)\)\)/, '\\1')
  if fix != txt
    File.write(css, fix)
    puts "filter: patched CSS relative colors in #{css}"
  end
end

# doxygen adds a hidden link to doxygen_crawl.html (a page for web crawlers)
# that doxysphinx does not publish: drop it to avoid a broken link
['./doxygen/html/index.html', './doxygen2/html/index.html'].each do |page|
  next unless File.exist?(page)
  txt = File.read(page)
  fix = txt.gsub('<a href="doxygen_crawl.html"></a>', '')
  File.write(page, fix) if fix != txt
end

index='./doxygen2/html/genindex.html'
if File.exist?(index)
  system("sed -i .bak 's/(C\+\+ class)/(MATLAB class)/g' #{index}")
  system("sed -i .bak 's/(C\+\+ function)/(MATLAB function)/g' #{index}")
end
#system("sed -i .bak 's/(C\+\+ class)/(class)/g' #{index}");
#system("sed -i .bak 's/(C\+\+ function)/(function)/g' #{index}");
#FileUtils.rm "#{index}.bak"

Dir.glob("./doxygen2/html/*.html").each do |f|
  puts "filter: #{f}"
  out = "";
  File.open(f,"r") do |file|
    file.each_line do |line|
      line.gsub!(/<span class="pre">in<\/span> *<em><span class="pre">(self|ignoredArg)<\/span><\/em>,*/,'');
      line.gsub!(/ *<span class="pre">in<\/span> */,'');
      line.gsub!(/<em><span class="pre">(self|ignoredArg)<\/span><\/em>,? */,'');
      line.gsub!(/<span class="pre">(self|ignoredArg)\)<\/span>/,'<span class="sig-paren">)</span>');
      line.gsub!(
        /<span class="pre">(in<\/span> *)/,
        '<span class="sig-paren">()</span>'
      )
      line.gsub!(
        /<span class="pre">\(in<\/span> *<span class="pre">(self|ignoredArg)\)<\/span>/,
        '<span class="sig-paren">()</span>'
      )
      out += line;
    end
  end
  File.open(f,"w") do |file|
    file.write(out)
  end
end
